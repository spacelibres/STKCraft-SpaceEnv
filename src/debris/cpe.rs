//! MASTER cell-passage event (CPE) diagnostic dump.
//!
//! MASTER writes `.cpe` files only when the expert dump switch is enabled in
//! `master.inp`. Each line is one sampled cell-passage event with 21 published
//! columns. The files are local diagnostics, not part of the standard
//! population distribution; this reader does not imply that the dump can be
//! redistributed.
//!
//! The event-level relation is
//!
//! ```text
//! flux = 31.5576 * target_residence * density_per_km3 * velocity_km_s
//! ```
//!
//! so [`MasterCpeEvent::event_density_per_km3`] recovers the density that the
//! official run used for that event. That density belongs to the sampled
//! five-dimensional population group; it is not the marginal density stored
//! in the spatial-density cube.

use core::fmt;

use super::spectrum::EVENT_FLUX_FACTOR;

/// One event from a MASTER `.cpe` dump.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MasterCpeEvent {
    /// 1-based event number written by MASTER.
    pub number: u64,
    /// Event flux contribution, `1/m^2/yr`.
    pub flux_per_m2_year: f64,
    /// Target residence fraction in the cell, `delta_t / T`.
    pub target_residence: f64,
    /// Source identifier: 10 for human-made, 11 for meteoroid background.
    pub source: u32,
    pub object_mass_kg: f64,
    pub object_diameter_m: f64,
    pub target_true_latitude_deg: f64,
    pub relative_velocity_km_s: f64,
    pub azimuth_deg: f64,
    pub elevation_deg: f64,
    pub altitude_km: f64,
    pub right_ascension_deg: f64,
    pub declination_deg: f64,
    pub surface_velocity_km_s: f64,
    pub surface_angle_deg: f64,
    pub epoch_year: f64,
    pub ballistic_limit_m: f64,
    pub conchoid_diameter_m: f64,
    pub semi_major_axis_km: f64,
    pub eccentricity: f64,
    pub inclination_deg: f64,
}

impl MasterCpeEvent {
    /// Density implied by the event flux relation, `1/km^3`.
    ///
    /// Returns `None` for negative/non-finite flux, residence outside `(0, 1]`,
    /// non-positive/non-finite velocity, or unrepresentable arithmetic.
    pub fn event_density_per_km3(&self) -> Option<f64> {
        if !self.flux_per_m2_year.is_finite()
            || self.flux_per_m2_year < 0.0
            || !self.target_residence.is_finite()
            || self.target_residence <= 0.0
            || self.target_residence > 1.0
            || !self.relative_velocity_km_s.is_finite()
            || self.relative_velocity_km_s <= 0.0
        {
            return None;
        }
        let denominator = EVENT_FLUX_FACTOR * self.target_residence * self.relative_velocity_km_s;
        if !denominator.is_finite() || denominator <= 0.0 {
            return None;
        }
        let density = self.flux_per_m2_year / denominator;
        (density.is_finite() && (density > 0.0 || self.flux_per_m2_year == 0.0)).then_some(density)
    }
}

/// Header fields read from a `.cpe` dump.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct MasterCpeHeader {
    /// `Most recent reference Epoch`, as `(year, month)`.
    pub reference_epoch: Option<(i32, u8)>,
    /// `Datafile version`, for example 2408.
    pub datafile_version: Option<u32>,
    /// Target `(semi-major axis [km], eccentricity, inclination [deg], RAAN [deg], AoP [deg])`.
    pub target: Option<[f64; 5]>,
}

/// A parsed `.cpe` dump.
///
/// A full dump has about one million events. Use [`MasterCpe::parse_limited`]
/// when only the first events are needed.
#[derive(Debug, Clone, PartialEq)]
pub struct MasterCpe {
    pub header: MasterCpeHeader,
    pub records: Vec<MasterCpeEvent>,
}

impl MasterCpe {
    /// Parse every event in the dump.
    pub fn parse(text: &str) -> Result<Self, CpeError> {
        Self::parse_limited(text, usize::MAX)
    }

    /// Parse at most `limit` events.
    pub fn parse_limited(text: &str, limit: usize) -> Result<Self, CpeError> {
        let mut header = MasterCpeHeader::default();
        let mut records = Vec::new();
        for (offset, raw) in text.lines().enumerate() {
            let line_number = offset + 1;
            let line = raw.trim_end_matches('\r');
            if line.trim().is_empty() {
                continue;
            }
            if line.starts_with('#') {
                parse_header_line(&mut header, line);
                continue;
            }
            if records.len() >= limit {
                break;
            }
            records.push(parse_event(line, line_number)?);
        }
        if records.is_empty() {
            return Err(CpeError::NoRecords);
        }
        Ok(Self { header, records })
    }
}

/// Failure while reading a `.cpe` dump.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CpeError {
    WrongFieldCount {
        line: usize,
        expected: usize,
        actual: usize,
    },
    InvalidNumber {
        line: usize,
        field: usize,
        text: String,
    },
    NoRecords,
}

impl fmt::Display for CpeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::WrongFieldCount {
                line,
                expected,
                actual,
            } => write!(
                f,
                "line {line}: expected {expected} columns, found {actual}"
            ),
            Self::InvalidNumber { line, field, text } => {
                write!(f, "line {line}, column {field}: invalid number '{text}'")
            }
            Self::NoRecords => write!(f, "file contains no CPE records"),
        }
    }
}

impl std::error::Error for CpeError {}

fn parse_header_line(header: &mut MasterCpeHeader, line: &str) {
    let text = line.trim_start_matches('#').trim();
    if let Some(rest) = text.strip_prefix("Most recent reference Epoch:") {
        header.reference_epoch = parse_reference_epoch(rest.trim());
    } else if let Some(rest) = text.strip_prefix("Datafile version:") {
        header.datafile_version = rest
            .split_whitespace()
            .next()
            .and_then(|token| token.parse::<u32>().ok());
    } else if text.starts_with("orbiting target") {
        header.target = parse_target(text);
    }
}

fn parse_reference_epoch(text: &str) -> Option<(i32, u8)> {
    let (year, month) = text.split_once('/')?;
    let year = year.trim().parse::<i32>().ok()?;
    let month = month.trim().parse::<u8>().ok()?;
    if (1..=12).contains(&month) {
        Some((year, month))
    } else {
        None
    }
}

fn parse_target(text: &str) -> Option<[f64; 5]> {
    let rest = text.rsplit_once(')').map(|(_, tail)| tail).unwrap_or(text);
    let values: Vec<f64> = rest
        .split(',')
        .filter_map(|part| part.split_whitespace().next())
        .filter_map(|token| token.parse::<f64>().ok())
        .collect();
    if values.len() == 5 && values.iter().all(|value| value.is_finite()) {
        Some([values[0], values[1], values[2], values[3], values[4]])
    } else {
        None
    }
}

fn parse_event(line: &str, line_number: usize) -> Result<MasterCpeEvent, CpeError> {
    let fields: Vec<&str> = line.split_whitespace().collect();
    if fields.len() != 21 {
        return Err(CpeError::WrongFieldCount {
            line: line_number,
            expected: 21,
            actual: fields.len(),
        });
    }
    let value = |index: usize| -> Result<f64, CpeError> {
        fields[index]
            .parse::<f64>()
            .ok()
            .filter(|value| value.is_finite())
            .ok_or_else(|| CpeError::InvalidNumber {
                line: line_number,
                field: index + 1,
                text: fields[index].to_string(),
            })
    };
    let number = fields[0]
        .parse::<u64>()
        .map_err(|_| CpeError::InvalidNumber {
            line: line_number,
            field: 1,
            text: fields[0].to_string(),
        })?;
    let source = fields[3]
        .parse::<u32>()
        .map_err(|_| CpeError::InvalidNumber {
            line: line_number,
            field: 4,
            text: fields[3].to_string(),
        })?;

    Ok(MasterCpeEvent {
        number,
        flux_per_m2_year: value(1)?,
        target_residence: value(2)?,
        source,
        object_mass_kg: value(4)?,
        object_diameter_m: value(5)?,
        target_true_latitude_deg: value(6)?,
        relative_velocity_km_s: value(7)?,
        azimuth_deg: value(8)?,
        elevation_deg: value(9)?,
        altitude_km: value(10)?,
        right_ascension_deg: value(11)?,
        declination_deg: value(12)?,
        surface_velocity_km_s: value(13)?,
        surface_angle_deg: value(14)?,
        epoch_year: value(15)?,
        ballistic_limit_m: value(16)?,
        conchoid_diameter_m: value(17)?,
        semi_major_axis_km: value(18)?,
        eccentricity: value(19)?,
        inclination_deg: value(20)?,
    })
}
