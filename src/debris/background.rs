//! Thin SI adapters for quantized background data; no event or final-spectrum corrections.
use super::meteoroid::{
    cell_for_direction, gruen_flux, gruen_mass_borders, CpmDatabase, CpmShell, MassCdf, MassWindow,
    MeteoroidCell, MeteoroidError, CPM_COLS, CPM_ROWS, CPM_TOP_MASS_LOG10_KG, INCLINATION_STEP_DEG,
    KM_PER_AU, METEROID_POPULATIONS, ORBIT_STEP,
};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const NATIVE_ELEVATIONS: usize = 36;
const ACTIVE_GROUPS: usize = CPM_ROWS * NATIVE_ELEVATIONS;

fn si_borders(logs: [f64; 7]) -> Result<[f64; 7], MeteoroidError> {
    let masses = logs.map(|x| 10f64.powf(x));
    if masses.iter().any(|x| !x.is_finite() || *x <= 0.) || masses.windows(2).any(|w| w[0] >= w[1])
    {
        return Err(error(
            "mass borders are not positive finite increasing SI values",
        ));
    }
    Ok(masses)
}
fn validate_cdf(cdf: &MassCdf) -> Result<(), MeteoroidError> {
    if cdf
        .survival()
        .iter()
        .any(|x| !x.is_finite() || !(0.0..=1.0).contains(x))
        || cdf.log10_mass_kg().iter().any(|x| !x.is_finite())
    {
        return Err(error("nonfinite or invalid mass CDF"));
    }
    Ok(())
}
fn error(s: &str) -> MeteoroidError {
    MeteoroidError { message: s.into() }
}
#[derive(Debug, Clone, Copy)]
/// Validated geocentric radius and equatorial direction with caller-supplied solar phase.
pub struct MeteoroidLocation {
    radius_m: f64,
    ra: f64,
    dec: f64,
    solar: f64,
}
impl MeteoroidLocation {
    /// Validate positive finite radius in metres, finite angles in radians and declination
    /// in [-pi/2, pi/2]; normalize RA and solar phase modulo 2pi.
    pub fn new(
        radius_m: f64,
        ra_rad: f64,
        dec_rad: f64,
        solar_longitude_rad: f64,
    ) -> Result<Self, MeteoroidError> {
        if !radius_m.is_finite()
            || radius_m <= 0.
            || !ra_rad.is_finite()
            || !solar_longitude_rad.is_finite()
            || !dec_rad.is_finite()
            || !(-FRAC_PI_2..=FRAC_PI_2).contains(&dec_rad)
        {
            return Err(error("invalid meteoroid location"));
        }
        Ok(Self {
            radius_m,
            ra: ra_rad.rem_euclid(TAU),
            dec: dec_rad,
            solar: solar_longitude_rad.rem_euclid(TAU),
        })
    }
}
#[derive(Debug, Clone)]
/// Supplied CPM shell coverage without extrapolation or additional corrections.
pub struct CpmBackground {
    database: CpmDatabase,
}
impl CpmBackground {
    /// Reject empty coverage and headers whose SI conversions are not positive finite.
    pub fn new(database: CpmDatabase) -> Result<Self, MeteoroidError> {
        if database.shells().is_empty() {
            return Err(error("empty CPM database"));
        }
        for shell in database.shells() {
            let (lo, hi) = shell.radius_km();
            for value in [lo * 1000., hi * 1000., shell.density_g_cm3() * 1000.] {
                if !value.is_finite() || value <= 0. {
                    return Err(error("CPM SI conversion outside positive finite range"));
                }
            }
            si_borders(shell.mass_borders(CPM_TOP_MASS_LOG10_KG))?;
        }
        Ok(Self { database })
    }
    /// Parsed database retaining all stored groups including the opaque tail.
    pub fn database(&self) -> &CpmDatabase {
        &self.database
    }
    /// Select a shell and symmetry cell without interpolation. Shells include their
    /// inner endpoint; only the final supplied shell includes its outer endpoint.
    /// Missing coverage returns an error.
    pub fn at(&self, location: MeteoroidLocation) -> Result<CpmBackgroundCell<'_>, MeteoroidError> {
        let shells = self.database.shells();
        let shell = shells
            .iter()
            .enumerate()
            .find(|(i, s)| {
                let (lo, hi) = s.radius_km();
                location.radius_m >= lo * 1000.
                    && (location.radius_m < hi * 1000.
                        || (*i + 1 == shells.len() && location.radius_m == hi * 1000.))
            })
            .map(|(_, s)| s)
            .ok_or_else(|| error("radius outside supplied CPM shells"))?;
        let cell = cell_for_direction(
            location.ra.to_degrees(),
            location.dec.to_degrees(),
            location.solar.to_degrees(),
        )
        .ok_or_else(|| error("invalid direction"))?;
        Ok(CpmBackgroundCell { shell, cell })
    }
}
#[derive(Debug, Clone, Copy)]
/// Borrowed quantized shell and symmetry-cell data at one location.
pub struct CpmBackgroundCell<'a> {
    shell: &'a CpmShell,
    cell: MeteoroidCell,
}
impl CpmBackgroundCell<'_> {
    /// One-based source shell number.
    pub fn shell_number(&self) -> u8 {
        self.shell.shell().0
    }
    /// Existing folded 8 by 4 symmetry-cell indices.
    pub fn cell(&self) -> MeteoroidCell {
        self.cell
    }
    /// Geocentric [inner, outer] shell boundaries in metres.
    pub fn radius_range_m(&self) -> [f64; 2] {
        let (a, b) = self.shell.radius_km();
        [a * 1000., b * 1000.]
    }
    /// Source material density converted to kg/m^3.
    pub fn material_density_kg_m3(&self) -> f64 {
        self.shell.density_g_cm3() * 1000.
    }
    /// Seven positive increasing mass boundaries in kg. CPM appends MASTER 8.2.3
    /// -2 log10(kg), distinct from the 2020 report upper border; PRM appends -1.
    pub fn mass_borders_kg(&self) -> [f64; 7] {
        self.shell
            .mass_borders(CPM_TOP_MASS_LOG10_KG)
            .map(|x| 10f64.powf(x))
    }
    /// Source focusing, shielding, asteroid, Core, A, B and C switches.
    /// These describe source settings; this adapter applies no further correction.
    pub fn native_switches(&self) -> [bool; 7] {
        self.shell.switches()
    }
    /// Legacy global full-window probability table. For class-conditional sampling,
    /// choose u between `survival[start]` and `survival[end]`, where the indices
    /// come from class_knots(class),
    /// rather than independently using arbitrary 0..1 values for each class.
    /// CPM uses all five populations without filtering by header switches.
    pub fn mass_cdf(&self) -> Result<MassCdf, MeteoroidError> {
        let borders = self.shell.mass_borders(CPM_TOP_MASS_LOG10_KG);
        si_borders(borders)?;
        let cdf = MassCdf::from_populations(&METEROID_POPULATIONS, &borders)?;
        validate_cdf(&cdf)?;
        Ok(cdf)
    }
    /// Nonempty compressed groups in the native 72 by 36 prefix, not native events.
    pub fn groups(
        &self,
        mass_class: usize,
    ) -> Result<impl Iterator<Item = CpmBackgroundGroup> + '_, MeteoroidError> {
        let record = self
            .cell
            .record_index(mass_class)
            .ok_or_else(|| error("mass class must be 1..=6"))?;
        Ok((0..ACTIVE_GROUPS).filter_map(move |k| {
            let p = self.shell.particle(record, k / CPM_COLS, k % CPM_COLS)?;
            let azi = k / NATIVE_ELEVATIONS + 1;
            let ele = k % NATIVE_ELEVATIONS + 1;
            let step = 5f64.to_radians();
            Some(CpmBackgroundGroup {
                group_index: k,
                azimuth_index: azi,
                elevation_index: ele,
                flux_scale_per_m2_s: p.magnitude,
                weighted_flux_scale_per_m2_s: p.weighted_magnitude(),
                family_weights: p.family_weights,
                velocity_band_m_s: [
                    (p.velocity_km_s - super::MeteoroidParticle::VELOCITY_BAND_KM_S) * 1000.,
                    p.velocity_km_s * 1000.,
                ],
                semi_major_axis_band_m: [
                    p.semi_major_axis_au * KM_PER_AU * 1000.,
                    (p.semi_major_axis_au + ORBIT_STEP) * KM_PER_AU * 1000.,
                ],
                eccentricity_band: [p.eccentricity, p.eccentricity + ORBIT_STEP],
                inclination_band_rad: [
                    p.inclination_deg.to_radians(),
                    (p.inclination_deg + INCLINATION_STEP_DEG).to_radians(),
                ],
                native_azimuth_band_rad: [-PI + (azi - 1) as f64 * step, -PI + azi as f64 * step],
                native_elevation_band_rad: [
                    -FRAC_PI_2 + (ele - 1) as f64 * step,
                    -FRAC_PI_2 + ele as f64 * step,
                ],
            })
        }))
    }
}
/// Raw quantized group scales retaining source settings (see native_switches).
/// No additional focusing, shielding, mass-window or final-spectrum corrections.
#[derive(Debug, Clone, Copy)]
pub struct CpmBackgroundGroup {
    /// Zero-based index in the active 72 by 36 prefix.
    pub group_index: usize,
    /// One-based native azimuth index, 1..=72.
    pub azimuth_index: usize,
    /// One-based native elevation index, 1..=36.
    pub elevation_index: usize,
    /// Raw X group scale in m^-2 s^-1, before the family-weight sum.
    pub flux_scale_per_m2_s: f64,
    /// Existing f64 weight policy, not native f32 bitwise arithmetic.
    pub weighted_flux_scale_per_m2_s: f64,
    /// Native storage order: asteroid, Core, A, B, C.
    pub family_weights: [f64; 5],
    /// [lower, upper] velocity quantization box in m/s; sampling subtracts from upper.
    pub velocity_band_m_s: [f64; 2],
    /// [lower, upper] heliocentric semi-major-axis box in metres.
    pub semi_major_axis_band_m: [f64; 2],
    /// [lower, upper] dimensionless eccentricity quantization box.
    pub eccentricity_band: [f64; 2],
    /// [lower, upper] heliocentric inclination box in radians.
    pub inclination_band_rad: [f64; 2],
    /// [lower, upper] native local azimuth box in radians, not a global frame.
    pub native_azimuth_band_rad: [f64; 2],
    /// [lower, upper] native local elevation box in radians, not a global frame.
    pub native_elevation_band_rad: [f64; 2],
}
/// Grün spherical-target background; no local Earth focusing or shielding.
#[derive(Debug, Clone)]
pub struct GruenBackground {
    borders: [f64; 7],
    cdf: MassCdf,
}
impl GruenBackground {
    /// Parse six PRM log10(kg) borders, append MASTER 8.2.3 upper -1 and
    /// validate SI representability before constructing the full-window CDF.
    pub fn from_prm(text: &str) -> Result<Self, MeteoroidError> {
        let borders = gruen_mass_borders(text)?;
        let masses = si_borders(borders)?;
        let cdf = MassCdf::from_gruen(&borders, MassWindow::full(&borders))?;
        validate_cdf(&cdf)?;
        Ok(Self {
            borders: masses,
            cdf,
        })
    }
    /// Seven positive increasing mass boundaries in kg. CPM appends MASTER 8.2.3
    /// -2 log10(kg), distinct from the 2020 report upper border; PRM appends -1.
    pub fn mass_borders_kg(&self) -> [f64; 7] {
        self.borders
    }
    /// Legacy global full-window probability table. For class-conditional sampling,
    /// choose u between `survival[start]` and `survival[end]`, where the indices
    /// come from class_knots(class),
    /// rather than independently using arbitrary 0..1 values for each class.
    /// This table uses the Grun spherical-target spectrum.
    pub fn mass_cdf(&self) -> &MassCdf {
        &self.cdf
    }
    /// Spherical-target cumulative flux in m^-2 s^-1, using the kernel factor four.
    /// Reject nonfinite masses and masses outside the inclusive PRM window.
    pub fn spherical_integral_flux_per_m2_s(&self, mass_kg: f64) -> Result<f64, MeteoroidError> {
        if !mass_kg.is_finite() || mass_kg < self.borders[0] || mass_kg > self.borders[6] {
            return Err(error("mass outside PRM window"));
        }
        let flux = gruen_flux(mass_kg);
        if !flux.is_finite() || flux < 0. {
            return Err(error("invalid Grun flux"));
        }
        Ok(flux)
    }
    /// Difference of cumulative spherical fluxes in m^-2 s^-1.
    /// Reject reversed or out-of-domain endpoints; equal valid endpoints return zero.
    pub fn spherical_flux_between_per_m2_s(
        &self,
        lower_kg: f64,
        upper_kg: f64,
    ) -> Result<f64, MeteoroidError> {
        if lower_kg > upper_kg {
            return Err(error("reversed mass interval"));
        }
        Ok(self.spherical_integral_flux_per_m2_s(lower_kg)?
            - self.spherical_integral_flux_per_m2_s(upper_kg)?)
    }
}
