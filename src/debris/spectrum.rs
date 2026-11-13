//! MASTER differential flux spectra.
//!
//! Reads the project's normalized annual differential CSV, not raw MASTER `.dia`
//! or arbitrary MIDAS mission/cumulative/rate products. Callers must supply the
//! documented units and normalization; parsing performs no annualization.

use core::fmt;

/// One differential flux spectrum, all values in `1/m^2/yr`.
#[derive(Debug, Clone, PartialEq)]
pub struct MasterSpectrum {
    diameters_m: Vec<f64>,
    human_made: Vec<f64>,
    meteoroids: Vec<f64>,
    streams: Vec<f64>,
    total: Vec<f64>,
}

/// One row of a spectrum.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpectrumBin {
    pub diameter_m: f64,
    pub human_made_flux: f64,
    pub meteoroids_flux: f64,
    pub streams_flux: f64,
    pub total_flux: f64,
}

/// Failure while reading a spectrum CSV.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SpectrumError {
    pub line: usize,
    pub message: String,
}

impl fmt::Display for SpectrumError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "line {}: {}", self.line, self.message)
    }
}

impl std::error::Error for SpectrumError {}

impl MasterSpectrum {
    /// Parse the project-normalized annual differential CSV (optional header).
    ///
    /// Expected columns: `diameter_m`, `human_made_flux`, `meteoroids_flux`,
    /// `streams_flux`, `total_flux`.
    pub fn parse(text: &str) -> Result<Self, SpectrumError> {
        let mut diameters = Vec::new();
        let mut human = Vec::new();
        let mut meteoroids = Vec::new();
        let mut streams = Vec::new();
        let mut total = Vec::new();

        for (number, raw) in text.lines().enumerate() {
            let line = number + 1;
            let trimmed = raw.trim();
            if trimmed.is_empty() {
                continue;
            }
            let fields: Vec<&str> = trimmed.split(',').map(str::trim).collect();
            if fields.first() == Some(&"diameter_m") {
                if fields
                    != [
                        "diameter_m",
                        "human_made_flux",
                        "meteoroids_flux",
                        "streams_flux",
                        "total_flux",
                    ]
                {
                    return Err(SpectrumError {
                        line,
                        message: "unexpected header".to_string(),
                    });
                }
                continue;
            }
            if fields.len() != 5 {
                return Err(SpectrumError {
                    line,
                    message: format!("expected 5 columns, found {}", fields.len()),
                });
            }
            let values: Vec<f64> = fields
                .iter()
                .map(|value| {
                    value.parse::<f64>().map_err(|_| SpectrumError {
                        line,
                        message: format!("invalid number '{value}'"),
                    })
                })
                .collect::<Result<_, _>>()?;
            let names = [
                "diameter_m",
                "human_made_flux",
                "meteoroids_flux",
                "streams_flux",
                "total_flux",
            ];
            for (field, value) in values.iter().enumerate() {
                if !value.is_finite()
                    || (if field == 0 {
                        *value <= 0.0
                    } else {
                        *value < 0.0
                    })
                {
                    return Err(SpectrumError {
                        line,
                        message: format!(
                            "invalid {}: must be finite and {}",
                            names[field],
                            if field == 0 {
                                "positive"
                            } else {
                                "nonnegative"
                            }
                        ),
                    });
                }
            }
            if diameters
                .last()
                .is_some_and(|previous| values[0] <= *previous)
            {
                return Err(SpectrumError {
                    line,
                    message: "diameter_m must be strictly increasing".to_string(),
                });
            }
            diameters.push(values[0]);
            human.push(values[1]);
            meteoroids.push(values[2]);
            streams.push(values[3]);
            total.push(values[4]);
        }

        let count = diameters.len();
        if count < 2 {
            return Err(SpectrumError {
                line: 1,
                message: "spectrum needs at least two bins".to_string(),
            });
        }
        Ok(Self {
            diameters_m: diameters,
            human_made: human,
            meteoroids,
            streams,
            total,
        })
    }

    pub fn len(&self) -> usize {
        self.diameters_m.len()
    }

    pub fn is_empty(&self) -> bool {
        self.diameters_m.is_empty()
    }

    pub fn bins(&self) -> impl Iterator<Item = SpectrumBin> + '_ {
        (0..self.len()).map(move |index| self.bin(index))
    }

    pub fn bin(&self, index: usize) -> SpectrumBin {
        SpectrumBin {
            diameter_m: self.diameters_m[index],
            human_made_flux: self.human_made[index],
            meteoroids_flux: self.meteoroids[index],
            streams_flux: self.streams[index],
            total_flux: self.total[index],
        }
    }

    /// Approximate edges from adjacent geometric means of printed centres.
    ///
    /// End edges extrapolate the nearest local centre ratio.
    pub fn bin_edges(&self) -> Vec<f64> {
        let first = self.diameters_m[0].sqrt();
        let second = self.diameters_m[1].sqrt();
        let mut edges = Vec::with_capacity(self.len() + 1);
        edges.push(self.diameters_m[0] * (first / second));
        for pair in self.diameters_m.windows(2) {
            edges.push(pair[0].sqrt() * pair[1].sqrt());
        }
        let last = self.len() - 1;
        edges.push(
            self.diameters_m[last]
                * (self.diameters_m[last].sqrt() / self.diameters_m[last - 1].sqrt()),
        );
        edges
    }

    /// Half-open lookup using edges inferred from rounded centres.
    /// This is separate from the native histogram epsilon in `diameter_bin_100`.
    pub fn bin_for_diameter(&self, diameter_m: f64) -> Option<usize> {
        if !diameter_m.is_finite() {
            return None;
        }
        let edges = self.bin_edges();
        if diameter_m < edges[0] || diameter_m >= *edges.last()? {
            return None;
        }
        Some(edges.partition_point(|edge| *edge <= diameter_m) - 1)
    }
}

/// Conversion from `1/km^3 * km/s` to `1/m^2/yr`.
///
/// `31,557,600 s/yr * 1e-6`, where `1e-6` converts the resulting `1/km^2` to `1/m^2`.
pub const EVENT_FLUX_FACTOR: f64 = 31.5576;

/// Number of diameter classes in the reference output grid.
pub const DIAMETER_BINS: usize = 100;
/// Configured lower bound of the reference output grid, metres.
pub const DIAMETER_MIN_M: f64 = 1.0e-6;
/// Logarithmic width of one reference-grid class, decades.
pub const DIAMETER_BIN_WIDTH_DECADES: f64 = 0.08;

/// Native histogram acceptance for the configured reference grid (1e-6..100 m,
/// 100 classes, 0.08 decades), not every official 100-bin configuration.
/// The log offset assigns exact cuts to the lower bin. Output-bin acceptance
/// is distinct from physical size filtering: values just above 100 can enter
/// the last bin. Verified against 12 initialized synthetic source-17 calls to
/// MASTER flxdis_ (9036 stride); this does not validate complete model output.
pub fn diameter_bin_100(diameter_m: f64) -> Option<usize> {
    if !diameter_m.is_finite() || diameter_m <= 0.0 {
        return None;
    }
    let index =
        ((diameter_m.log10() - DIAMETER_MIN_M.log10() - 1e-8) / DIAMETER_BIN_WIDTH_DECADES).floor();
    if index < 0.0 || index >= DIAMETER_BINS as f64 {
        None
    } else {
        Some(index as usize)
    }
}

/// Flux contribution of a population event, in 1/m^2/year.
///
/// The expression is 31.5576 * residence_fraction * number_density_per_km3 *
/// velocity_km_s. The caller supplies quantities in this event's convention.
pub fn event_flux_per_m2_year(
    residence_fraction: f64,
    number_density_per_km3: f64,
    relative_velocity_km_s: f64,
) -> f64 {
    EVENT_FLUX_FACTOR * residence_fraction * number_density_per_km3 * relative_velocity_km_s
}
