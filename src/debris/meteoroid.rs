//! MASTER meteoroid background and annual stream tables.
//!
//! Supported inputs include Divine-Staubach CPM shells, Grun PRM parameters,
//! and Jenniskens/Cour-Palais STR stream tables. These are separate model inputs.
//! The 72 x 37 storage presentation is not an angular grid: supported CPM
//! queries consume the contiguous 72 x 36 prefix with stride 36.
//! Cour-Palais activity nodes use days of year; Jenniskens peaks use solar longitude.
//!
//! The interfaces provide table decoding, shell/cell selection, mass conversion,
//! bounded mass-distribution helpers and stream-spectrum shapes. They do not
//! provide the complete arbitrary-orbit environment integration pipeline.

use core::fmt;
use std::path::Path;

use super::spectrum::{
    DIAMETER_BINS, DIAMETER_BIN_WIDTH_DECADES, DIAMETER_MIN_M, EVENT_FLUX_FACTOR,
};

/// Text header: 40 lines of 75 bytes (73 characters plus CRLF padding).
const CPM_HEADER_LINES: usize = 40;
const CPM_HEADER_LINE_BYTES: usize = 75;
const CPM_HEADER_TEXT_BYTES: usize = 73;
/// 32 space cells x 6 mass classes.
const CPM_RECORDS: usize = 192;
/// Rows in the raw rectangular storage presentation, not native angular bins.
pub(super) const CPM_ROWS: usize = 72;
/// Columns in the raw rectangular storage presentation. Native `getmet` scans
/// a contiguous 72 * 36 prefix with stride 36; the remaining 72 groups form
/// a record tail whose purpose is unknown, not one padding group per row.
pub(super) const CPM_COLS: usize = 37;
/// One quantised particle group.
pub const CPM_UNIT_BYTES: usize = 11;
const CPM_DATA_BYTES: usize = CPM_RECORDS * CPM_ROWS * CPM_COLS * CPM_UNIT_BYTES;
/// ASCII banner appended after the data block.
const CPM_TRAILER_BYTES: usize = 800;
const CPM_FILE_BYTES: usize =
    CPM_HEADER_LINES * CPM_HEADER_LINE_BYTES + CPM_DATA_BYTES + CPM_TRAILER_BYTES;

/// Byte bias applied to every quantised value in a `.cpm` unit.
const CPM_BIAS: u32 = 1;
/// Base of the mantissa/exponent pack used by the magnitude field.
const CPM_PACK_BASE: u32 = 250;
const CPM_MANTISSA: u32 = 1000;
const CPM_EXPONENT_BIAS: i32 = 36;

/// Velocity of the zero byte of the velocity field, km/s.
const VELOCITY_ORIGIN_KM_S: f64 = 73.0;
/// Velocity quantisation step, km/s.
const VELOCITY_STEP_KM_S: f64 = 0.28;
/// Lower clamp MASTER applies to the summed family weights.
const FAMILY_WEIGHT_FLOOR: f64 = 1.0e-10;
/// Semi-major-axis and eccentricity quantisation step.
pub(super) const ORBIT_STEP: f64 = 0.005;
/// Inclination quantisation step, degrees.
pub(super) const INCLINATION_STEP_DEG: f64 = 0.5;
/// Kilometres per astronomical unit used by `getmet.f90`.
pub const KM_PER_AU: f64 = 1.495_978_706_6e8;
/// Step of the background mass grid, decades of `log10(mass/kg)`.
///
/// `metcor_` overwrites the mass-dimension step in `xd2drn` with 0.04 before it
/// builds `rlgmmet`, so the grid is five times finer than the mass borders.
pub const MASS_GRID_STEP_DECADES: f64 = 0.04;
/// Upper border `cpmhdr_` appends after the six `.cpm` mass borders for
/// `jbackgroundmodel = 1`, `log10(kg)`.
///
/// The Grün mode (`jbackgroundmodel = 2`) appends -1 instead; see
/// [`GRUEN_TOP_MASS_LOG10_KG`].
pub const CPM_TOP_MASS_LOG10_KG: f64 = -2.0;
/// Upper Grun-background mass border, expressed as log10(kg).
pub const GRUEN_TOP_MASS_LOG10_KG: f64 = -1.0;
/// Normalisation stops at this survival value; `metcor_` truncates the table
/// when a bin falls below it.
const CDF_CUTOFF: f64 = 1.0e-50;

/// Diameter in metres of a spherical particle with mass in kilograms.
///
/// The density input is in g/cm^3. The conversion is d = (6 m / (pi rho))^(1/3)
/// with the corresponding unit conversion. Returns NaN for non-positive inputs.
pub fn diameter_m_from_mass_kg(mass_kg: f64, density_g_cm3: f64) -> f64 {
    if mass_kg.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater)
        || density_g_cm3.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater)
    {
        return f64::NAN;
    }
    (6.0 * mass_kg / (std::f64::consts::PI * density_g_cm3 * 1000.0)).cbrt()
}

/// Mass in kilograms of a spherical particle with diameter in metres.
///
/// The density input is in g/cm^3. This is the inverse of
/// [`diameter_m_from_mass_kg`], evaluated as `(100 d)^3 * (pi rho) / 6000`.
/// Returns NaN for non-positive inputs.
pub fn mass_kg_from_diameter_m(diameter_m: f64, density_g_cm3: f64) -> f64 {
    if !diameter_m.is_finite()
        || !density_g_cm3.is_finite()
        || diameter_m <= 0.0
        || density_g_cm3 <= 0.0
    {
        return f64::NAN;
    }
    let scaled = 100.0 * diameter_m;
    scaled.powf(3.0) * ((std::f64::consts::PI * density_g_cm3) / 6000.0)
}

/// Space cells per `.cpm` record set (8 x 4 folded 22.5 degree bins).
pub const CPM_SPACE_CELLS: usize = 32;
/// Mass classes per space cell.
pub const CPM_MASS_CLASSES: usize = 6;
/// Fixed MASTER 8.2.3 meteoroid-frame obliquity, degrees.
/// This model convention is not a general precise J2000 frame definition.
pub const OBLIQUITY_DEG: f64 = 23.439_281_071_611_187;
// Native eq2ecl_ constants; preserve the stored doubles rather than recomputing
// their sine/cosine from the derived angle (which can round differently).
const MASTER_COS_OBLIQUITY: f64 = 0.917_482_131_768_607_4;
const MASTER_SIN_OBLIQUITY: f64 = 0.397_776_995_168_563_9;
/// Width of one `ra`/`dec` bin in the `.cpm` header, degrees.
pub const CPM_BIN_WIDTH_DEG: f64 = 22.5;

/// One background population: a three-knot log-log mass spectrum.
///
/// MASTER carries five populations. Each is described by three
/// `(log10(mass/kg), log10(flux))` knots; `metcor_` fits the unique quadratic
/// through those knots and integrates it over every mass bin.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MassPopulation {
    /// Population name, as used by the `.inp` switch that enables it.
    pub name: &'static str,
    /// The three mass knots, `log10(kg)`, in ascending order.
    pub log10_mass_kg: [f64; 3],
    /// `log10` of the cumulative flux at each knot.
    pub log10_flux: [f64; 3],
    /// `lmetpop` switch; a disabled population contributes to no bin.
    pub enabled: bool,
}

/// Five background-population spectra used by this implementation.
///
/// Each population has three log10 mass knots and three log10 flux knots.
/// The tables are part of the implementation rather than the supplied CPM files.
/// See [`POPULATION_SWITCH_ORDER`] for the input-switch mapping.
pub const METEROID_POPULATIONS: [MassPopulation; 5] = [
    MassPopulation {
        name: "Asteroidal",
        log10_mass_kg: [-9.0, -7.0, 3.0],
        log10_flux: [-7.3, -9.0, -25.0],
        enabled: true,
    },
    MassPopulation {
        name: "Core",
        log10_mass_kg: [-13.0, -9.0, -5.0],
        log10_flux: [-3.7, -6.4, -12.0],
        enabled: true,
    },
    MassPopulation {
        name: "A",
        log10_mass_kg: [-15.0, -13.0, -9.0],
        log10_flux: [-3.2, -5.0, -13.5],
        enabled: true,
    },
    MassPopulation {
        name: "B",
        log10_mass_kg: [-19.0, -15.0, -11.0],
        log10_flux: [-3.0, -6.0, -13.5],
        enabled: true,
    },
    MassPopulation {
        name: "C",
        log10_mass_kg: [-21.0, -17.0, -13.0],
        log10_flux: [-3.0, -7.2, -13.5],
        enabled: true,
    },
];

/// Indices in [`METEROID_POPULATIONS`] selected by the five population switches.
/// The file order is Core, Asteroidal, A, B, C; the first two entries map to
/// population indices 1 and 0 respectively.
pub const POPULATION_SWITCH_ORDER: [usize; 5] = [1, 0, 2, 3, 4];

/// [`METEROID_POPULATIONS`] with the five `.inp` switches applied.
///
/// `switches` is in file order (Core, Asteroidal, A, B, C); anything the file
/// turns off is marked `enabled = false`.
pub fn populations_from_switches(switches: [bool; 5]) -> [MassPopulation; 5] {
    let mut populations = METEROID_POPULATIONS;
    for (index, switch) in switches.iter().enumerate() {
        populations[POPULATION_SWITCH_ORDER[index]].enabled = *switch;
    }
    populations
}

impl MassPopulation {
    /// Coefficients `[c0, c1, c2]` of the quadratic through three knots.
    ///
    /// The recurrence accumulates elementary symmetric sums and then the nodal
    /// polynomials weighted by the flux values. Arithmetic grouping is preserved.
    pub fn log10_flux_polynomial(&self) -> [f64; 3] {
        let x = self.log10_mass_kg;
        let y = self.log10_flux;
        let mut s = [0.0f64; 3];
        s[2] = -x[0];
        for (offset, node) in x.iter().enumerate().skip(1) {
            let mut j = 2 - offset;
            while j <= 1 {
                s[j] -= s[j + 1] * node;
                j += 1;
            }
            s[2] -= node;
        }
        let mut coefficients = [0.0f64; 3];
        for j in 0..3 {
            let mut phi = 3.0f64;
            for k in (1..=2).rev() {
                phi = phi * x[j] + k as f64 * s[k];
            }
            let scale = y[j] / phi;
            let mut b = 1.0f64;
            for k in (0..3).rev() {
                coefficients[k] += scale * b;
                b = b * x[j] + s[k];
            }
        }
        coefficients
    }

    /// `log10` of the population flux at `log10_mass_kg`.
    ///
    /// Outside the knot range this extrapolates the quadratic, exactly as
    /// `metcor_` does for bins above the largest knot.
    pub fn log10_flux_at(&self, log10_mass_kg: f64) -> f64 {
        let [c0, c1, c2] = self.log10_flux_polynomial();
        (c0 + c1 * log10_mass_kg) + c2 * (log10_mass_kg * log10_mass_kg)
    }
}

/// Evaluate 10 raised to the population polynomial at log10_mass_kg.
/// The exponent is grouped as `(c0 + c1 x) + c2 x^2`.
fn flux(polynomial: [f64; 3], log10_mass_kg: f64) -> f64 {
    let [c0, c1, c2] = polynomial;
    let exponent = (c0 + c1 * log10_mass_kg) + c2 * (log10_mass_kg * log10_mass_kg);
    10f64.powf(exponent)
}

/// Grun (1985) three-term background function.
///
/// Input mass is in kilograms and is converted internally to grams. The
/// expression evaluates four times the sum of the three model terms. Supply
/// positive mass. Use the documented GrunBackground wrapper for target-specific
/// integral-flux quantities and units.
pub fn gruen_flux(mass_kg: f64) -> f64 {
    let grams = 1000.0 * mass_kg;
    let part1 = (2200.0 * grams.powf(0.306) + 15.0).powf(-4.38);
    let part2 = 1.3e-9 * (1e27 * grams.powf(4.0) + (1e11 * grams.powf(2.0) + grams)).powf(-0.36);
    let part3 = 1.3e-16 * (1e6 * grams.powf(2.0) + grams).powf(-0.85);
    4.0 * (part3 + (part1 + part2))
}

/// The `log10(mass)` window `metcor_` builds the CDF grid over.
///
/// The three fields mirror the three inputs the reference mixes: the grid start
/// from `rlgmup(kmcl(1))`, and the analysis thresholds `xmdlim`, converted to
/// mass by `metmas_` ([`mass_kg_from_diameter_m`] when they are diameters).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MassWindow {
    /// Where the grid starts, `log10(kg)`; `rlgmup(kmcl(1))`.
    pub grid_start_log10_kg: f64,
    /// Upper analysis limit, `log10(kg)`; clips the grid (`idend_us`).
    pub analysis_upper_log10_kg: f64,
    /// Lower analysis limit, `log10(kg)`. It is what narrows `kmcl` — and hence
    /// the grid start the caller passes — and in the Grün branch it also leaves
    /// the bins below it empty (`idstart_us`).
    pub analysis_lower_log10_kg: f64,
}

impl MassWindow {
    /// The window that covers the whole grid for `borders`.
    pub fn full(borders: &[f64; CPM_MASS_CLASSES + 1]) -> Self {
        Self {
            grid_start_log10_kg: borders[0],
            analysis_upper_log10_kg: borders[CPM_MASS_CLASSES],
            analysis_lower_log10_kg: borders[0],
        }
    }
}

/// Global mass survival function used before the mass-to-diameter conversion.
///
/// `getmet` draws a uniform `u` and inverts this table on a uniform
/// `log10(mass)` grid. [`MassCdf::from_populations`] rebuilds the background
/// table from the five population spectra; [`MassCdf::new`] accepts a table
/// read from elsewhere. `class_start` / `class_end` are the per-mass-class knot
/// ranges, indexed by a 1-based mass class (index 0 is unused).
#[derive(Debug, Clone)]
pub struct MassCdf {
    cdf: Vec<f64>,
    log_mass: Vec<f64>,
    class_start: [usize; 7],
    class_end: [usize; 7],
}

impl MassCdf {
    /// Build a sampler from the CDF, the `log10(mass/kg)` grid and the six
    /// per-class knot ranges.
    pub fn new(
        cdf: Vec<f64>,
        log_mass: Vec<f64>,
        class_start: [usize; 7],
        class_end: [usize; 7],
    ) -> Result<Self, MeteoroidError> {
        if cdf.len() != log_mass.len() || cdf.len() < 2 {
            return Err(MeteoroidError::new(
                "mass CDF and log-mass grid must have the same length >= 2",
            ));
        }
        for window in cdf.windows(2) {
            if window[1] > window[0] + 1e-12 {
                return Err(MeteoroidError::new("mass CDF must be non-increasing"));
            }
        }
        for class in 1..=CPM_MASS_CLASSES {
            let start = class_start[class];
            let end = class_end[class];
            if start >= cdf.len() || end >= cdf.len() || start > end {
                return Err(MeteoroidError::new(format!(
                    "mass class {class} has an invalid knot range {start}..={end}"
                )));
            }
        }
        Ok(Self {
            cdf,
            log_mass,
            class_start,
            class_end,
        })
    }

    /// Build the background survival table from five population spectra.
    ///
    /// `borders` contains six lower log10 mass borders followed by the upper border
    /// of the final class. Grun PRM borders are read separately by [`gruen_mass_borders`].
    /// Use [`MassCdf::from_populations_windowed`] for a restricted analysis window.
    ///
    /// The grid retains its starting knot, then uses midpoint samples of 0.04-decade
    /// bins. Enabled populations contribute the difference of their fluxes at each
    /// bin's limits. Per-bin sums are made non-increasing, normalized by the first
    /// bin and truncated below 1e-50. The supplied borders define six class ranges.
    pub fn from_populations(
        populations: &[MassPopulation],
        borders: &[f64; CPM_MASS_CLASSES + 1],
    ) -> Result<Self, MeteoroidError> {
        Self::from_populations_windowed(populations, borders, MassWindow::full(borders))
    }

    /// Build [`MassCdf::from_populations`] over an explicit analysis window.
    ///
    /// The window limits the grid and upper truncation while model class borders
    /// remain unchanged. Classes below the grid are empty. The per-bin values inside
    /// the retained window match the full-grid calculation.
    /// [`MassWindow::analysis_lower_log10_kg`] is not used by this branch.
    pub fn from_populations_windowed(
        populations: &[MassPopulation],
        borders: &[f64; CPM_MASS_CLASSES + 1],
        window: MassWindow,
    ) -> Result<Self, MeteoroidError> {
        if populations.is_empty() {
            return Err(MeteoroidError::new("no mass populations supplied"));
        }
        let polynomials: Vec<[f64; 3]> = populations
            .iter()
            .map(MassPopulation::log10_flux_polynomial)
            .collect();
        Self::from_bin_fluxes(borders, window, |lo, hi, _bin| {
            let mut value = 0.0;
            for (population, polynomial) in populations.iter().zip(polynomials.iter()) {
                if !population.enabled {
                    continue;
                }
                let lowest = population.log10_mass_kg[0];
                let highest = population.log10_mass_kg[2];
                if !(hi >= lowest && highest >= lo) {
                    continue;
                }
                let start = if lowest > lo { lowest } else { lo };
                value += flux(*polynomial, start) - flux(*polynomial, hi);
            }
            value
        })
    }

    /// Build a Grun-background survival table.
    ///
    /// Grid construction, class boundaries, normalization and cutoff follow
    /// [`MassCdf::from_populations`]. Bin contributions come from [`gruen_flux`]
    /// evaluated at mass edges. Values below the analysis lower bound start empty;
    /// the non-increasing pass may form an initial plateau.
    pub fn from_gruen(
        borders: &[f64; CPM_MASS_CLASSES + 1],
        window: MassWindow,
    ) -> Result<Self, MeteoroidError> {
        let step = MASS_GRID_STEP_DECADES;
        let first = ((window.analysis_lower_log10_kg - window.grid_start_log10_kg) / step + 1.0)
            .trunc()
            .max(1.0);
        Self::from_bin_fluxes(borders, window, |lo, hi, bin| {
            if (bin as f64) < first {
                return 0.0;
            }
            gruen_flux(10f64.powf(lo)) - gruen_flux(10f64.powf(hi))
        })
    }

    /// Grid, plateau, normalisation, cut-off and class ranges shared by both
    /// background models; `bin_flux` returns the per-bin height.
    fn from_bin_fluxes(
        borders: &[f64; CPM_MASS_CLASSES + 1],
        window: MassWindow,
        mut bin_flux: impl FnMut(f64, f64, usize) -> f64,
    ) -> Result<Self, MeteoroidError> {
        for pair in borders.windows(2) {
            if !pair[0].is_finite() || !pair[1].is_finite() || pair[1] <= pair[0] {
                return Err(MeteoroidError::new("mass borders must be increasing"));
            }
        }
        let step = MASS_GRID_STEP_DECADES;
        let lower = window.grid_start_log10_kg;
        if !lower.is_finite() || borders[CPM_MASS_CLASSES] <= lower {
            return Err(MeteoroidError::new(
                "the mass grid range is empty or not finite",
            ));
        }
        let last = ((borders[CPM_MASS_CLASSES] - lower) / step + 1.0).trunc();
        if last.is_nan() || last < 1.0 {
            return Err(MeteoroidError::new(
                "mass borders leave no room for a mass grid",
            ));
        }
        let mut last = last as usize;
        if window.analysis_upper_log10_kg.is_finite() {
            let limited = ((window.analysis_upper_log10_kg - lower) / step + 1.0).trunc();
            if limited.is_nan() {
                return Err(MeteoroidError::new("upper mass limit is not finite"));
            }
            let limited = limited.max(0.0) as usize;
            last = last.min(limited);
            if last < 1 {
                return Err(MeteoroidError::new(
                    "upper mass limit leaves no room for a mass grid",
                ));
            }
        }

        let mut log_mass = Vec::with_capacity(last + 1);
        let mut values = Vec::with_capacity(last + 1);
        log_mass.push(lower);
        values.push(0.0);
        for bin in 1..=last {
            let hi = step * bin as f64 + lower;
            let lo = step * (bin - 1) as f64 + lower;
            log_mass.push(0.5 * (lo + hi));
            values.push(bin_flux(lo, hi, bin));
        }

        let mut bin = last;
        while bin >= 2 {
            if values[bin] > values[bin - 1] {
                values[bin - 1] = values[bin];
            }
            bin -= 1;
        }

        let reference = values[1];
        if reference.is_nan() || reference <= 0.0 {
            return Err(MeteoroidError::new(
                "the lowest mass bin has no population flux",
            ));
        }
        let mut cdf = Vec::with_capacity(last + 1);
        cdf.push(1.0);
        let mut stop = last;
        for (offset, value) in values[1..].iter().enumerate() {
            let survival = value / reference;
            if survival < CDF_CUTOFF {
                stop = offset;
                break;
            }
            cdf.push(survival);
        }
        log_mass.truncate(stop + 1);

        let mut class_start = [0usize; 7];
        let mut class_end = [0usize; 7];
        for class in 1..=CPM_MASS_CLASSES {
            for (offset, knot) in log_mass.iter().enumerate().skip(1).take(stop) {
                if borders[class] <= *knot {
                    break;
                }
                class_start[class] = class_end[class - 1] + 1;
                class_end[class] = offset;
            }
            if class_end[class] < class_start[class] {
                // The grid ends inside this class; MASTER leaves an empty
                // `idsmet..idemet` range, which cannot draw a mass.
                class_start[class] = 0;
                class_end[class] = 0;
            }
        }

        Self::new(cdf, log_mass, class_start, class_end)
    }

    /// The survival values, `1.0` at index 0 and non-increasing afterwards.
    pub fn survival(&self) -> &[f64] {
        &self.cdf
    }

    /// The `log10(mass/kg)` grid the survival values refer to.
    pub fn log10_mass_kg(&self) -> &[f64] {
        &self.log_mass
    }

    /// First and last knot index of a 1-based mass class.
    ///
    /// Returns `None` outside `1..=6`; `(0, 0)` means the class holds no knots,
    /// which is how `metcor_` marks a class above the sampled grid.
    pub fn class_knots(&self, mass_class: usize) -> Option<(usize, usize)> {
        if !(1..=CPM_MASS_CLASSES).contains(&mass_class) {
            return None;
        }
        Some((self.class_start[mass_class], self.class_end[mass_class]))
    }

    /// Invert a class survival table to obtain mass in kilograms.
    ///
    /// `u` is in [0, 1] and the mass class is 1-based. Returns None for a class outside
    /// 1..=6, non-finite u or u below the class's final knot. Interpolation is in
    /// log10 mass between the selected adjacent knots before exponentiation.
    pub fn sample_mass_kg(&self, mass_class: usize, u: f64) -> Option<f64> {
        if !(1..=CPM_MASS_CLASSES).contains(&mass_class)
            || !u.is_finite()
            || !(0.0..=1.0).contains(&u)
        {
            return None;
        }
        let start = self.class_start[mass_class];
        let end = self.class_end[mass_class];
        if start == 0 {
            return None;
        }
        let mut k = start;
        while k < end && u <= self.cdf[k] {
            k += 1;
        }
        if u <= self.cdf[k] {
            return None;
        }
        let previous = k - 1;
        let span = self.cdf[k] - self.cdf[previous];
        let log_mass = if span.abs() < f64::EPSILON {
            self.log_mass[k]
        } else {
            self.log_mass[previous]
                + (u - self.cdf[previous]) / span * (self.log_mass[k] - self.log_mass[previous])
        };
        Some(10f64.powf(log_mass))
    }
}

/// Sky cell of the meteoroid background.
///
/// The grid is neither equatorial nor a plain ecliptic binning: the longitude
/// index counts 22.5 degree bins away from the **apex** (the ecliptic direction
/// 90 degrees from the Sun), and the latitude index counts 22.5 degree bins of
/// |ecliptic latitude|. Both folds follow the symmetry of the Divine-Staubach
/// population about the apex/antapex and the ecliptic plane.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MeteoroidCell {
    /// 1..=8, measured from the apex.
    pub longitude_index: u8,
    /// 1..=4, measured from the ecliptic plane.
    pub latitude_index: u8,
    /// 0..=31, `4 * (longitude_index - 1) + (latitude_index - 1)`.
    pub cell: u8,
}

impl MeteoroidCell {
    /// Record index for a 1-based mass class, `6 * cell + (mass - 1)`.
    pub fn record_index(&self, mass_class: usize) -> Option<usize> {
        CpmShell::record_index(usize::from(self.cell) + 1, mass_class)
    }
}

/// Sky cell for an equatorial direction and explicit solar model phase.
///
/// Angles are in degrees. The rotation uses the fixed model obliquity
/// [`OBLIQUITY_DEG`]. The algorithm bins distance from the solar-relative apex
/// in 22.5-degree steps, with eight longitude and four latitude indices.
/// The phase is a caller input; no calendar or ephemeris conversion is performed.
pub fn cell_for_direction(
    ra_deg: f64,
    dec_deg: f64,
    solar_ecliptic_longitude_deg: f64,
) -> Option<MeteoroidCell> {
    if !(ra_deg.is_finite() && dec_deg.is_finite() && solar_ecliptic_longitude_deg.is_finite()) {
        return None;
    }
    let ra = ra_deg.to_radians();
    let dec = dec_deg.to_radians();
    let (sin_ra, cos_ra) = ra.sin_cos();
    let (sin_dec, cos_dec) = dec.sin_cos();
    let (sin_epsilon, cos_epsilon) = (MASTER_SIN_OBLIQUITY, MASTER_COS_OBLIQUITY);

    // Equatorial to ecliptic: rotate about the x axis by -obliquity.
    let x = cos_dec * cos_ra;
    let y = cos_dec * sin_ra;
    let z = sin_dec;
    let y_ecliptic = y * cos_epsilon + z * sin_epsilon;
    let z_ecliptic = -y * sin_epsilon + z * cos_epsilon;

    let longitude = y_ecliptic.atan2(x).to_degrees().rem_euclid(360.0);
    let latitude = z_ecliptic.clamp(-1.0, 1.0).asin().to_degrees();

    fold_direction(longitude, latitude, solar_ecliptic_longitude_deg + 90.0)
}

/// Fold an already-frame-local direction into the 8x4 symmetry cell.
///
/// This is the index rule `cell_for_direction` applies after the equatorial to
/// ecliptic rotation, factored out because `colseg_` folds the *control-volume*
/// direction the same way: the orbital record `MAIN__` hands to `colseg_` is
/// already expressed in the Sun-referenced ecliptic frame, so the apex sits at
/// 90 degrees of that frame and no rotation is involved. Reproducing the official
/// `ktcpe(3..4)` of the mode 1 run needs this form.
///
/// ```text
/// distance        = circular distance between longitude and apex
/// longitude_index = clamp(8 - floor(distance / 22.5), 1, 8)
/// latitude_index  = clamp(1 + floor(|latitude| / 22.5), 1, 4)
/// ```
pub fn fold_direction(
    longitude_deg: f64,
    latitude_deg: f64,
    apex_deg: f64,
) -> Option<MeteoroidCell> {
    if !(longitude_deg.is_finite() && latitude_deg.is_finite() && apex_deg.is_finite()) {
        return None;
    }
    let difference = (longitude_deg - apex_deg).rem_euclid(360.0);
    let distance = difference.min(360.0 - difference);
    let longitude_index = (8.0 - (distance / CPM_BIN_WIDTH_DEG).floor()).clamp(1.0, 8.0) as u8;
    let latitude_index =
        (1.0 + (latitude_deg.abs() / CPM_BIN_WIDTH_DEG).floor()).clamp(1.0, 4.0) as u8;

    Some(MeteoroidCell {
        longitude_index,
        latitude_index,
        cell: 4 * (longitude_index - 1) + (latitude_index - 1),
    })
}

/// Failure while reading a MASTER meteoroid file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MeteoroidError {
    pub message: String,
}

impl MeteoroidError {
    fn new(message: impl Into<String>) -> Self {
        Self {
            message: message.into(),
        }
    }
}

impl fmt::Display for MeteoroidError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for MeteoroidError {}

/// One quantised particle group from a `.cpm` record.
///
/// Values are quantization-box anchors: velocity is at the upper edge,
/// while orbital-element anchors are at the lower edge. MASTER's
/// sampler is not uniform across fields: velocity subtracts the random step,
/// the orbit elements add it, and the family weights and magnitude use the
/// stored value directly. The table itself only bounds the box, so callers that
/// need a sampled value must apply the same rule.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MeteoroidParticle {
    /// Group scale X before the family-weight sum, in m^-2 s^-1.
    /// It is not a mass or a per-steradian density.
    pub magnitude: f64,
    /// Population weights for the Core, asteroidal, A, B and C families.
    pub family_weights: [f64; 5],
    /// Particle velocity, km/s.
    pub velocity_km_s: f64,
    /// Heliocentric semi-major axis, AU.
    pub semi_major_axis_au: f64,
    pub eccentricity: f64,
    /// Inclination, degrees.
    pub inclination_deg: f64,
}

impl MeteoroidParticle {
    /// Decode one 11-byte unit. Returns `None` for the empty marker, which is
    /// all eleven bytes set to the bias value.
    ///
    /// The caller must have validated the unit first; `CpmShell::parse` rejects
    /// files containing a zero byte inside the data block, so every unit in a
    /// parsed shell decodes.
    pub fn decode(unit: &[u8; CPM_UNIT_BYTES]) -> Option<Self> {
        if unit.iter().all(|byte| *byte == CPM_BIAS as u8) {
            return None;
        }
        let field = |index: usize| u32::from(unit[index]) - CPM_BIAS;

        let packed = field(0) * CPM_PACK_BASE + field(1);
        let exponent = (packed / CPM_MANTISSA) as i32 - CPM_EXPONENT_BIAS;
        let mantissa = f64::from(packed % CPM_MANTISSA) / f64::from(CPM_MANTISSA);

        Some(Self {
            magnitude: mantissa * 10f64.powi(exponent),
            family_weights: [
                f64::from(field(2)) / 200.0,
                f64::from(field(3)) / 200.0,
                f64::from(field(4)) / 200.0,
                f64::from(field(5)) / 200.0,
                f64::from(field(6)) / 200.0,
            ],
            velocity_km_s: VELOCITY_ORIGIN_KM_S - VELOCITY_STEP_KM_S * f64::from(field(7)),
            semi_major_axis_au: ORBIT_STEP * f64::from(field(8)),
            eccentricity: ORBIT_STEP * f64::from(field(9)),
            inclination_deg: INCLINATION_STEP_DEG * f64::from(field(10)),
        })
    }

    /// Width of the velocity quantisation box, km/s.
    pub const VELOCITY_BAND_KM_S: f64 = VELOCITY_STEP_KM_S;

    /// Heliocentric semi-major axis in kilometres.
    pub fn semi_major_axis_km(&self) -> f64 {
        self.semi_major_axis_au * KM_PER_AU
    }

    /// Sum of the five family weights, clamped to MASTER's `1e-10` floor.
    ///
    /// `getmet` sums only the families enabled in the run input, uses the sum as
    /// the normalisation denominator, and multiplies it into
    /// `magnitude * 1e6 / velocity`. This type carries no family switches, so all
    /// five weights are summed; callers that disable a family should zero it
    /// first.
    pub fn family_weight_total(&self) -> f64 {
        self.family_weights
            .iter()
            .sum::<f64>()
            .max(FAMILY_WEIGHT_FLOOR)
    }

    /// Family weights divided by [`Self::family_weight_total`].
    pub fn normalised_family_weights(&self) -> [f64; 5] {
        let total = self.family_weight_total();
        self.family_weights.map(|weight| weight / total)
    }

    /// Group flux scale X * sum(weights), in m^-2 s^-1.
    /// Target geometry and the getflx correction factors are not applied.
    pub fn weighted_magnitude(&self) -> f64 {
        self.magnitude * self.family_weight_total()
    }

    /// Group spatial-density scale in km^-3 using this particle's velocity.
    ///
    /// The expression is magnitude times the family-weight sum times 1e6 divided by
    /// velocity in km/s. It is an intermediate quantity, not a final flux spectrum.
    /// The helper uses f64 quantized weights, does not sample within a velocity box,
    /// and does not apply later background/stream corrections.
    pub fn spatial_density_per_km3(&self) -> f64 {
        self.weighted_magnitude() * 1e6 / self.velocity_km_s
    }

    /// Legacy name for [`Self::spatial_density_per_km3`], with unchanged values.
    /// Its old per-steradian/per-second unit label was incorrect.
    #[deprecated(note = "Use spatial_density_per_km3; this value has units km^-3")]
    pub fn flux_scale_per_sr_s(&self) -> f64 {
        self.spatial_density_per_km3()
    }

    /// Annual flux contribution of the group, `1/m^2/yr`.
    ///
    /// For the default Divine-Staubach run with all five families enabled,
    /// `getmet` passes `magnitude * Σw * 1e6 * 31.5576` to `resbld_` as the
    /// per-event scale for the tested mode 2 sphere with unit correction
    /// factors; the official differential spectrum is the sum of this
    /// value over the events in each diameter bin. `31.5576` is
    /// `31,557,600 s/yr * 1e-6` and is also [`EVENT_FLUX_FACTOR`]. The runtime
    /// check summed all 10,720 events and matched the official
    /// `master_d.dia` meteoroid column to its printed precision.
    /// This event helper does not apply the later background scaling when
    /// streams are active; raw background and stream components cannot be
    /// added directly to reproduce that combined reported spectrum.
    pub fn annual_flux_per_m2(&self) -> f64 {
        self.weighted_magnitude() * 1e6 * EVENT_FLUX_FACTOR
    }
}

/// One Divine-Staubach background shell (`mtbg_0N.cpm`).
#[derive(Debug, Clone)]
pub struct CpmShell {
    shell: u8,
    shell_count: u8,
    rmin_km: f64,
    rmax_km: f64,
    density_g_cm3: f64,
    mass_log10_kg: Vec<f64>,
    switches: [bool; 7],
    data: Vec<u8>,
}

impl CpmShell {
    /// Parse the supported v1 CPM profile: six mass classes and 22.5/5-degree grids.
    /// Other layouts are unsupported; this is not a universal file-format schema.
    pub fn parse(bytes: &[u8]) -> Result<Self, MeteoroidError> {
        if bytes.len() != CPM_FILE_BYTES {
            return Err(MeteoroidError::new(format!(
                "expected {CPM_FILE_BYTES} bytes, found {}",
                bytes.len()
            )));
        }
        let header = CpmHeader::parse(bytes)?;
        let start = CPM_HEADER_LINES * CPM_HEADER_LINE_BYTES;
        let data = &bytes[start..start + CPM_DATA_BYTES];
        if let Some(position) = data.iter().position(|byte| !(1..=250).contains(byte)) {
            return Err(MeteoroidError::new(format!(
                "byte outside supported CPM digit domain 1..250 at data offset {position}"
            )));
        }
        Ok(Self {
            shell: header.shell,
            shell_count: header.shell_count,
            rmin_km: header.rmin_km,
            rmax_km: header.rmax_km,
            density_g_cm3: header.density_g_cm3,
            mass_log10_kg: header.mass_log10_kg,
            switches: header.switches,
            data: data.to_vec(),
        })
    }

    pub fn parse_file(path: impl AsRef<Path>) -> Result<Self, MeteoroidError> {
        let bytes = std::fs::read(path.as_ref()).map_err(|error| {
            MeteoroidError::new(format!("{}: {error}", path.as_ref().display()))
        })?;
        Self::parse(&bytes)
    }

    /// 1-based shell number and total shell count from the header.
    pub fn shell(&self) -> (u8, u8) {
        (self.shell, self.shell_count)
    }

    /// Geocentric shell boundaries, km.
    pub fn radius_km(&self) -> (f64, f64) {
        (self.rmin_km, self.rmax_km)
    }

    pub fn density_g_cm3(&self) -> f64 {
        self.density_g_cm3
    }

    /// Diameter of a spherical particle of `mass_kg` at this shell's density.
    ///
    /// This is the deterministic half of MASTER's mass-to-size conversion; the
    /// shell's mass class and the family-weighted mass CDF decide which mass is
    /// sampled. See [`diameter_m_from_mass_kg`].
    pub fn diameter_m_for_mass(&self, mass_kg: f64) -> f64 {
        diameter_m_from_mass_kg(mass_kg, self.density_g_cm3)
    }

    /// Lower mass borders in `log10(kg)`; the top class is open ended.
    pub fn mass_log10_kg(&self) -> &[f64] {
        &self.mass_log10_kg
    }

    /// The header's six lower borders plus `top_log10_kg` as the seventh entry.
    ///
    /// This is the `rlgmup` layout [`MassCdf::from_populations`] expects. The
    /// `.cpm` header only carries the six lower borders; `cpmhdr_` appends -2
    /// for the `.cpm` background ([`CPM_TOP_MASS_LOG10_KG`]) and -1 for the
    /// Grün mode.
    pub fn mass_borders(&self, top_log10_kg: f64) -> [f64; CPM_MASS_CLASSES + 1] {
        let mut borders = [0.0; CPM_MASS_CLASSES + 1];
        borders[..CPM_MASS_CLASSES].copy_from_slice(&self.mass_log10_kg);
        borders[CPM_MASS_CLASSES] = top_log10_kg;
        borders
    }

    /// Header switches: gravitational focusing, Earth shielding, asteroidal,
    /// Core, A, B, C.
    pub fn switches(&self) -> [bool; 7] {
        self.switches
    }

    /// Record index for a 1-based space cell and mass class.
    ///
    /// `getmet.f90` reads `irec = 3001 + 29304 * (i70 + i74 - 1)` with the mass
    /// class as the fastest index and `i70 = 6 * (cell - 1)`.
    pub fn record_index(cell: usize, mass_class: usize) -> Option<usize> {
        if !(1..=CPM_SPACE_CELLS).contains(&cell) || !(1..=CPM_MASS_CLASSES).contains(&mass_class) {
            return None;
        }
        Some(CPM_MASS_CLASSES * (cell - 1) + (mass_class - 1))
    }

    /// Raw 11-byte unit in the 72 x 37 rectangular storage presentation.
    /// These row/column indices are not native azimuth/elevation indices.
    /// Native `getmet` consumes the 72 x 36 prefix with stride 36.
    pub fn unit(&self, record: usize, row: usize, column: usize) -> Option<&[u8; CPM_UNIT_BYTES]> {
        if record >= CPM_RECORDS || row >= CPM_ROWS || column >= CPM_COLS {
            return None;
        }
        let offset = ((record * CPM_ROWS + row) * CPM_COLS + column) * CPM_UNIT_BYTES;
        self.data[offset..offset + CPM_UNIT_BYTES].try_into().ok()
    }

    /// Decoded particle at a raw storage record, row and column.
    /// The 72 x 37 presentation does not map directly to native angular bins;
    /// see [`Self::unit`].
    ///
    /// Returns `None` when the indices are out of range or the unit is the
    /// empty marker; `unit` distinguishes those two cases.
    pub fn particle(&self, record: usize, row: usize, column: usize) -> Option<MeteoroidParticle> {
        MeteoroidParticle::decode(self.unit(record, row, column)?)
    }

    /// Every non-empty raw particle group in one record, including the opaque
    /// 72-group tail beyond the native 72 x 36 scan. Returned row/column values
    /// refer to storage presentation and must not be treated as angular bins.
    pub fn record_particles(
        &self,
        record: usize,
    ) -> impl Iterator<Item = (usize, usize, MeteoroidParticle)> + '_ {
        (0..CPM_ROWS).flat_map(move |row| {
            (0..CPM_COLS).filter_map(move |column| {
                let unit = self.unit(record, row, column)?;
                let particle = MeteoroidParticle::decode(unit)?;
                Some((row, column, particle))
            })
        })
    }
}

/// A collection of mtbg_01 through mtbg_07 CPM background shells.
///
/// Shell coverage uses a contiguous prefix ending at the last shell whose inner
/// radius is within the caller's maximum geocentric distance. Radius is supplied
/// by the caller; this type does not propagate a target orbit.
#[derive(Debug, Clone, Default)]
pub struct CpmDatabase {
    shells: Vec<CpmShell>,
}

impl CpmDatabase {
    /// Build from individual shells, ordered by shell number.
    pub fn from_shells(shells: Vec<CpmShell>) -> Result<Self, MeteoroidError> {
        if shells.is_empty() {
            return Err(MeteoroidError::new("no .cpm shells supplied"));
        }
        let mut shells = shells;
        shells.sort_by_key(|shell| shell.shell);
        for (index, shell) in shells.iter().enumerate() {
            if usize::from(shell.shell) != index + 1 {
                return Err(MeteoroidError::new(format!(
                    "shell numbers must be 1..=n, found {} at position {}",
                    shell.shell,
                    index + 1
                )));
            }
        }
        for pair in shells.windows(2) {
            if (pair[0].rmax_km - pair[1].rmin_km).abs() > 1.0e-9 {
                return Err(MeteoroidError::new(format!(
                    "shell {} ends at {} km but shell {} starts at {} km",
                    pair[0].shell, pair[0].rmax_km, pair[1].shell, pair[1].rmin_km
                )));
            }
        }
        Ok(Self { shells })
    }

    /// Read `mtbg_01.cpm` … from a directory, stopping at the first gap.
    pub fn from_directory(directory: impl AsRef<Path>) -> Result<Self, MeteoroidError> {
        let directory = directory.as_ref();
        let mut shells = Vec::new();
        for index in 1..=9u8 {
            let path = directory.join(format!("mtbg_{index:02}.cpm"));
            if !path.exists() {
                break;
            }
            shells.push(CpmShell::parse_file(path)?);
        }
        Self::from_shells(shells)
    }

    pub fn shells(&self) -> &[CpmShell] {
        &self.shells
    }

    /// Shells MASTER reads for a target whose maximum geocentric radius is
    /// `max_radius_km`.
    ///
    /// Returns an empty slice when the target stays below the first shell, which
    /// is what the official tool does: no `.cpm` file is opened and the
    /// meteoroid background contributes nothing.
    pub fn covering(&self, max_radius_km: f64) -> &[CpmShell] {
        let count = shell_prefix_len(self.shells.iter().map(|shell| shell.rmin_km), max_radius_km);
        &self.shells[..count]
    }

    /// The same rule as [`Self::covering`], returning shell numbers.
    pub fn covering_indices(&self, max_radius_km: f64) -> core::ops::Range<usize> {
        0..self.covering(max_radius_km).len()
    }
}

/// Length of the prefix of inner radii that is at most `max_radius_km`.
fn shell_prefix_len(radii: impl IntoIterator<Item = f64>, max_radius_km: f64) -> usize {
    radii
        .into_iter()
        .take_while(|radius| *radius <= max_radius_km)
        .count()
}

/// The non-data fields shared by `.cpm` and `.str` headers.
#[derive(Debug, Clone, PartialEq)]
pub struct MeteoroidHeader {
    pub density_g_cm3: f64,
    pub mass_log10_kg: Vec<f64>,
    pub rmin_km: f64,
    pub rmax_km: f64,
    pub ra_bin_deg: f64,
    pub dec_bin_deg: f64,
}

struct CpmHeader {
    shell: u8,
    shell_count: u8,
    density_g_cm3: f64,
    mass_log10_kg: Vec<f64>,
    rmin_km: f64,
    rmax_km: f64,
    switches: [bool; 7],
}

impl CpmHeader {
    fn parse(bytes: &[u8]) -> Result<Self, MeteoroidError> {
        let field = |index: usize| -> Result<&str, MeteoroidError> {
            let start = index * CPM_HEADER_LINE_BYTES;
            let chunk = &bytes[start..start + CPM_HEADER_TEXT_BYTES];
            let text = core::str::from_utf8(chunk)
                .map_err(|_| MeteoroidError::new(format!("header line {index} is not ASCII")))?;
            Ok(text.split('#').next().unwrap_or("").trim())
        };
        let numbers = |index: usize| -> Result<Vec<f64>, MeteoroidError> {
            field(index)?
                .split_whitespace()
                .map(|token| {
                    parse_fortran_float(token)
                        .filter(|value| value.is_finite())
                        .ok_or_else(|| {
                            MeteoroidError::new(format!(
                                "header line {index}: '{token}' is not a finite number"
                            ))
                        })
                })
                .collect()
        };

        if numbers(4)? != [1.0]
            || numbers(9)? != [CPM_MASS_CLASSES as f64]
            || numbers(12)? != [CPM_BIN_WIDTH_DEG, CPM_BIN_WIDTH_DEG]
            || numbers(13)? != [5.0, 5.0]
        {
            return Err(MeteoroidError::new(
                "unsupported CPM profile: require v1, six mass slots, 22.5/22.5 spatial and 5/5 angular widths",
            ));
        }

        let shells = field(5)?.split_whitespace().collect::<Vec<_>>();
        if shells.len() != 2 {
            return Err(MeteoroidError::new("header line 5 must hold shell / total"));
        }
        let shell = shells[0]
            .parse::<u8>()
            .map_err(|_| MeteoroidError::new("header line 5: invalid shell number"))?;
        let shell_count = shells[1]
            .parse::<u8>()
            .map_err(|_| MeteoroidError::new("header line 5: invalid shell count"))?;
        if shell == 0 || shell > shell_count {
            return Err(MeteoroidError::new(
                "header line 5: require 1 <= shell <= total",
            ));
        }

        let density = numbers(8)?;
        if density.len() != 1 || density[0] <= 0.0 {
            return Err(MeteoroidError::new(
                "header line 8 must hold one positive density",
            ));
        }
        let mass_log10_kg = numbers(10)?;
        if mass_log10_kg.len() != CPM_MASS_CLASSES
            || mass_log10_kg.windows(2).any(|pair| pair[0] >= pair[1])
        {
            return Err(MeteoroidError::new(
                "header line 10 must hold six increasing mass borders",
            ));
        }

        let radii = numbers(11)?;
        if radii.len() != 2 || radii[0] <= 0.0 || radii[0] >= radii[1] {
            return Err(MeteoroidError::new(
                "header line 11 must hold positive rmin < rmax",
            ));
        }
        let mut switches = [false; 7];
        for (index, switch) in switches.iter_mut().enumerate() {
            let line = 14 + index;
            *switch = match field(line)?.parse::<u8>() {
                Ok(0) => false,
                Ok(1) => true,
                _ => {
                    return Err(MeteoroidError::new(format!(
                        "header line {line}: expected flag 0 or 1"
                    )))
                }
            };
        }

        Ok(Self {
            shell,
            shell_count,
            density_g_cm3: density[0],
            mass_log10_kg,
            rmin_km: radii[0],
            rmax_km: radii[1],
            switches,
        })
    }
}

/// Mass borders of a Grün `mtbg_gruen.prm` header plus the appended top.
///
/// The `.prm` carries its own six lower borders (the shipped file has
/// `-15 -12 -10 -8 -5 -4`, unlike the `.cpm` shells) on the line marked
/// `mass borders`; `cpmhdr_` appends [`GRUEN_TOP_MASS_LOG10_KG`] as the seventh
/// entry, giving the `rlgmup` layout [`MassCdf::from_gruen`] expects.
pub fn gruen_mass_borders(text: &str) -> Result<[f64; CPM_MASS_CLASSES + 1], MeteoroidError> {
    let line = text
        .lines()
        .find(|line| line.contains("mass borders"))
        .ok_or_else(|| MeteoroidError::new("the header has no mass border line"))?;
    let values: Vec<f64> = line
        .split('#')
        .next()
        .unwrap_or("")
        .split_whitespace()
        .map(|token| {
            parse_fortran_float(token)
                .ok_or_else(|| MeteoroidError::new(format!("'{token}' is not a number")))
        })
        .collect::<Result<_, _>>()?;
    if values.len() != CPM_MASS_CLASSES {
        return Err(MeteoroidError::new(format!(
            "expected {CPM_MASS_CLASSES} mass borders, found {}",
            values.len()
        )));
    }
    let mut borders = [0.0; CPM_MASS_CLASSES + 1];
    borders[..CPM_MASS_CLASSES].copy_from_slice(&values);
    borders[CPM_MASS_CLASSES] = GRUEN_TOP_MASS_LOG10_KG;
    Ok(borders)
}

fn parse_fortran_float(token: &str) -> Option<f64> {
    let normalised = token.to_ascii_lowercase().replace('d', "e");
    let padded = if normalised.ends_with('.') {
        format!("{normalised}0")
    } else if normalised.starts_with('.') {
        format!("0{normalised}")
    } else {
        normalised
    };
    padded.parse::<f64>().ok()
}

/// Which stream model a `.str` file carries.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StreamModel {
    /// `mtas_cp.str`, 18 streams, Cour-Palais 1969 (NASA SP-8013).
    CourPalais,
    /// `mtas_jn.str`, 50 streams, Jenniskens 1994.
    Jenniskens,
}

/// Activity profile of one annual stream.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum StreamActivity {
    /// Cour-Palais piecewise linear profile over four day-of-year nodes.
    /// MASTER evaluates these on its 365-day annual grid, not in degrees.
    Plateau {
        nodes_day_of_year: [f64; 4],
        /// Dimensionless cumulative stream flux / average cumulative sporadic flux ratios,
        /// linearly interpolated at model day-of-year nodes; not mission-averaged ratios.
        fluxes: [f64; 4],
    },
    /// Jenniskens (1994) shape parameters.
    Jenniskens {
        /// RA drift in degrees per degree of solar longitude, not per day.
        ra_drift_per_solar_degree: f64,
        /// Declination drift in degrees per degree of solar longitude.
        dec_drift_per_solar_degree: f64,
        zhr_peak: f64,
        rise: [f64; 2],
        background_zhr: f64,
        background: [f64; 2],
        mass_index: f64,
        mass_to_flux: f64,
    },
}

/// One annual meteoroid stream.
#[derive(Debug, Clone, PartialEq)]
pub struct AnnualStream {
    /// Stream number from the file; `None` for tables without a number column.
    pub index: Option<u32>,
    pub name: String,
    /// Solar longitude of maximum activity, degrees, for Jenniskens tables.
    /// Cour-Palais supplies day-of-year nodes instead, so this is `None`.
    pub peak_solar_longitude_deg: Option<f64>,
    pub velocity_km_s: f64,
    pub radiant_ra_deg: f64,
    pub radiant_dec_deg: f64,
    pub enhancement: f64,
    pub activity: StreamActivity,
}

/// An annual stream table (`mtas_jn.str` or `mtas_cp.str`).
#[derive(Debug, Clone, PartialEq)]
pub struct StreamTable {
    header: MeteoroidHeader,
    model: StreamModel,
    streams: Vec<AnnualStream>,
}

impl StreamTable {
    /// Parse a `.str` table. The model is recognised from the row layout:
    /// Jenniskens rows carry a leading stream number and 15 numeric columns,
    /// Cour-Palais rows carry 12.
    pub fn parse(text: &str) -> Result<Self, MeteoroidError> {
        let lines: Vec<&str> = text.lines().collect();
        let header = parse_shared_header(&lines, 13)?;
        let separator = lines
            .iter()
            .position(|line| line.starts_with("#-"))
            .ok_or_else(|| MeteoroidError::new("missing column separator line"))?;
        let rows: Vec<&str> = lines[separator + 1..]
            .iter()
            .copied()
            .filter(|line| !line.trim().is_empty())
            .collect();
        if rows.is_empty() {
            return Err(MeteoroidError::new("no stream rows"));
        }

        let numbered = rows[0]
            .split_whitespace()
            .next()
            .map(|token| token.parse::<u32>().is_ok())
            .unwrap_or(false);
        let model = if numbered {
            StreamModel::Jenniskens
        } else {
            StreamModel::CourPalais
        };
        let streams = rows
            .iter()
            .enumerate()
            .map(|(index, line)| parse_stream_row(line, model, index + 1))
            .collect::<Result<_, _>>()?;

        Ok(Self {
            header,
            model,
            streams,
        })
    }

    pub fn parse_file(path: impl AsRef<Path>) -> Result<Self, MeteoroidError> {
        let text = std::fs::read_to_string(path.as_ref()).map_err(|error| {
            MeteoroidError::new(format!("{}: {error}", path.as_ref().display()))
        })?;
        Self::parse(&text)
    }

    pub fn model(&self) -> StreamModel {
        self.model
    }

    /// Shared header fields: meteoroid density, mass borders and radiant grid.
    pub fn header(&self) -> &MeteoroidHeader {
        &self.header
    }

    pub fn streams(&self) -> &[AnnualStream] {
        &self.streams
    }

    pub fn len(&self) -> usize {
        self.streams.len()
    }

    pub fn is_empty(&self) -> bool {
        self.streams.is_empty()
    }

    /// Look up a stream by its file name, case insensitive.
    pub fn by_name(&self, name: &str) -> Option<&AnnualStream> {
        self.streams
            .iter()
            .find(|stream| stream.name.eq_ignore_ascii_case(name))
    }

    /// Sum the 100-class Streams spectrum for per-stream annual totals.
    ///
    /// `totals_per_m2_year` is in table order (the same order as
    /// [`Self::streams`]); a missing tail is treated as zero. This is the
    /// Streams column of `master_d.dia` (see [`stream_diameter_spectrum_sum`]).
    pub fn diameter_spectrum(
        &self,
        totals_per_m2_year: &[f64],
        density_g_cm3: f64,
    ) -> [f64; DIAMETER_BINS] {
        stream_diameter_spectrum_sum(&self.streams, totals_per_m2_year, density_g_cm3)
    }
}

/// Lower and upper mass of the stream population, `log10(kg)`.
///
/// `strcor.f` stores these limits as `mbjm = (-10, -3)` for the Jenniskens table
/// and `mbcp = (-9, -3)` for Cour-Palais. A diameter class only receives stream
/// flux when its whole mass interval lies strictly inside this range, which is
/// why the official Streams column is empty below `4.8e-5 m` and above
/// `8.3e-3 m` for the default 1e-6 m threshold.
pub const STREAM_MASS_RANGE_LOG10_KG: [(f64, f64); 2] = [(-10.0, -3.0), (-9.0, -3.0)];

impl AnnualStream {
    /// Mass interval covered by the stream model, `log10(kg)`.
    pub fn mass_range_log10_kg(&self) -> (f64, f64) {
        match self.activity {
            StreamActivity::Jenniskens { .. } => STREAM_MASS_RANGE_LOG10_KG[0],
            StreamActivity::Plateau { .. } => STREAM_MASS_RANGE_LOG10_KG[1],
        }
    }

    /// Exponent `alpha` of the cumulative mass flux `ck * m^-alpha`.
    ///
    /// Cour-Palais carries no `alpha` column; `strcor.f` applies a fixed
    /// velocity-dependent law with the same `m^-1` dependence, so the exponent
    /// is 1. The velocity factor is constant per stream and cancels when the
    /// spectrum is normalised to the per-stream total.
    pub fn mass_flux_exponent(&self) -> f64 {
        match self.activity {
            StreamActivity::Jenniskens { mass_index, .. } => mass_index,
            StreamActivity::Plateau { .. } => 1.0,
        }
    }

    /// Coefficient `ck` of `ck * m^-alpha`. It cancels out of the normalised
    /// spectrum but is kept so the intermediate weights are the same as the
    /// official ones.
    pub fn mass_flux_coefficient(&self) -> f64 {
        match self.activity {
            StreamActivity::Jenniskens { mass_to_flux, .. } => mass_to_flux,
            StreamActivity::Plateau { .. } => 1.0,
        }
    }
}

/// Distribute a stream's annual flux over 100 diameter classes.
///
/// The distribution is built from cumulative mass flux at class edges, retaining
/// only classes wholly inside [`AnnualStream::mass_range_log10_kg`]. Weights are
/// normalized to total_flux_per_m2_year. Mass conversion uses m = pi rho d^3 / 6
/// with diameter in metres and density_g_cm3 in g/cm^3.
pub fn stream_diameter_spectrum(
    stream: &AnnualStream,
    total_flux_per_m2_year: f64,
    density_g_cm3: f64,
) -> [f64; DIAMETER_BINS] {
    let mut bins = [0.0; DIAMETER_BINS];
    if total_flux_per_m2_year.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater)
        || density_g_cm3.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater)
    {
        return bins;
    }
    let (log_min, log_max) = stream.mass_range_log10_kg();
    let mass_min = 10f64.powf(log_min);
    let mass_max = 10f64.powf(log_max);
    let alpha = stream.mass_flux_exponent();
    let coefficient = stream.mass_flux_coefficient();
    let ratio = 10f64.powf(DIAMETER_BIN_WIDTH_DECADES);
    let density_kg_m3 = density_g_cm3 * 1000.0;
    let mass_factor = core::f64::consts::PI * density_kg_m3 / 6.0;

    let mut weights = [0.0; DIAMETER_BINS];
    let mut total_weight = 0.0;
    let mut diameter = DIAMETER_MIN_M;
    for weight in &mut weights {
        let upper = diameter * ratio;
        let lower_mass = mass_factor * diameter.powi(3);
        let upper_mass = mass_factor * upper.powi(3);
        // The official test is strict: `mass_low > 10^mbjm(1)` and
        // `mass_high < 10^mbjm(2)`, so classes touching the limits are skipped.
        if lower_mass > mass_min && upper_mass < mass_max {
            let value = coefficient * (lower_mass.powf(-alpha) - upper_mass.powf(-alpha));
            if value > 0.0 {
                *weight = value;
                total_weight += value;
            }
        }
        diameter = upper;
    }
    if total_weight > 0.0 {
        for (bin, weight) in bins.iter_mut().zip(weights) {
            *bin = total_flux_per_m2_year * weight / total_weight;
        }
    }
    bins
}

/// Sum [`stream_diameter_spectrum`] over a set of streams.
///
/// `totals_per_m2_year` holds the annual flux of each stream, as produced by the
/// official `getstr`/`resbld` Monte-Carlo (`f_sp_ef[j]`). The shorter slice
/// decides how many streams are used. The result is the Streams column of
/// `master_d.dia`: a sum of per-stream normalised model distributions, not a
/// histogram of the sampled diameters.
pub fn stream_diameter_spectrum_sum(
    streams: &[AnnualStream],
    totals_per_m2_year: &[f64],
    density_g_cm3: f64,
) -> [f64; DIAMETER_BINS] {
    let mut total = [0.0; DIAMETER_BINS];
    for (stream, flux) in streams.iter().zip(totals_per_m2_year) {
        let bins = stream_diameter_spectrum(stream, *flux, density_g_cm3);
        for (sum, value) in total.iter_mut().zip(bins) {
            *sum += value;
        }
    }
    total
}

fn parse_shared_header(lines: &[&str], count: usize) -> Result<MeteoroidHeader, MeteoroidError> {
    let field = |index: usize| -> Result<&str, MeteoroidError> {
        let line = lines
            .get(index)
            .ok_or_else(|| MeteoroidError::new(format!("missing header line {index}")))?;
        Ok(line.split('#').next().unwrap_or("").trim())
    };
    if lines.len() < count {
        return Err(MeteoroidError::new("stream table header is truncated"));
    }
    let numbers = |index: usize| -> Result<Vec<f64>, MeteoroidError> {
        field(index)?
            .split_whitespace()
            .map(|token| {
                parse_fortran_float(token).ok_or_else(|| {
                    MeteoroidError::new(format!("header line {index}: '{token}' is not a number"))
                })
            })
            .collect()
    };
    let radii = numbers(11)?;
    let bins = numbers(12)?;
    if radii.len() != 2 || bins.len() != 2 {
        return Err(MeteoroidError::new(
            "header lines 12 and 13 must hold two numbers each",
        ));
    }
    Ok(MeteoroidHeader {
        density_g_cm3: numbers(8)?.first().copied().unwrap_or(f64::NAN),
        mass_log10_kg: numbers(10)?,
        rmin_km: radii[0],
        rmax_km: radii[1],
        ra_bin_deg: bins[0],
        dec_bin_deg: bins[1],
    })
}

fn parse_stream_row(
    line: &str,
    model: StreamModel,
    position: usize,
) -> Result<AnnualStream, MeteoroidError> {
    let tokens: Vec<&str> = line.split_whitespace().collect();
    let numeric_count = match model {
        StreamModel::CourPalais => 12,
        StreamModel::Jenniskens => 15,
    };
    let (index, name_start) = match model {
        StreamModel::CourPalais => (None, 0),
        StreamModel::Jenniskens => {
            let index = tokens
                .first()
                .and_then(|token| token.parse::<u32>().ok())
                .ok_or_else(|| {
                    MeteoroidError::new(format!("row {position}: missing stream number"))
                })?;
            (Some(index), 1)
        }
    };
    let name_end = tokens.len().saturating_sub(numeric_count);
    if name_end <= name_start {
        return Err(MeteoroidError::new(format!(
            "row {position}: expected {numeric_count} numeric columns"
        )));
    }
    let values = tokens[name_end..]
        .iter()
        .map(|token| {
            parse_fortran_float(token).ok_or_else(|| {
                MeteoroidError::new(format!("row {position}: '{token}' is not a number"))
            })
        })
        .collect::<Result<Vec<_>, _>>()?;

    let name = tokens[name_start..name_end].join(" ");

    let (
        peak_solar_longitude_deg,
        velocity_km_s,
        radiant_ra_deg,
        radiant_dec_deg,
        enhancement,
        activity,
    ) = match model {
        StreamModel::CourPalais => (
            None,
            values[8],
            values[9],
            values[10],
            values[11],
            StreamActivity::Plateau {
                nodes_day_of_year: [values[0], values[2], values[4], values[6]],
                fluxes: [values[1], values[3], values[5], values[7]],
            },
        ),
        StreamModel::Jenniskens => (
            Some(values[0]),
            values[13],
            values[1],
            values[3],
            values[14],
            StreamActivity::Jenniskens {
                ra_drift_per_solar_degree: values[2],
                dec_drift_per_solar_degree: values[4],
                zhr_peak: values[5],
                rise: [values[6], values[7]],
                background_zhr: values[8],
                background: [values[9], values[10]],
                mass_index: values[11],
                mass_to_flux: values[12],
            },
        ),
    };

    Ok(AnnualStream {
        index,
        name,
        peak_solar_longitude_deg,
        velocity_km_s,
        radiant_ra_deg,
        radiant_dec_deg,
        enhancement,
        activity,
    })
}
