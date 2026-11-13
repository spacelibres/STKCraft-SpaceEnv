//! CelesTrak's 31-column, unquoted CSSI CSV reader.
//!
//! Missing values remain None. Flux quality is independent of geomagnetic
//! coverage. Lag, averaging, interpolation, extrapolation and observed/adjusted
//! conversion are not implicit. Legacy fixed-width syntax is not accepted.
use core::fmt;
use stkcraft_time::calendar::{days_in_month, Calendar};

const HEADER: &str = "DATE,BSRN,ND,KP1,KP2,KP3,KP4,KP5,KP6,KP7,KP8,KP_SUM,AP1,AP2,AP3,AP4,AP5,AP6,AP7,AP8,AP_AVG,CP,C9,ISN,F10.7_OBS,F10.7_ADJ,F10.7_DATA_TYPE,F10.7_OBS_CENTER81,F10.7_OBS_LAST81,F10.7_ADJ_CENTER81,F10.7_ADJ_LAST81";

/// A validated proleptic Gregorian UT day, without a model-specific lag.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct ActivityDate {
    year: i32,
    month: u8,
    day: u8,
}

impl ActivityDate {
    /// Construct a civil day; years 1 through 9999 are supported by this format.
    pub fn new(year: i32, month: u8, day: u8) -> Result<Self, SpaceWeatherError> {
        let length = days_in_month(year, month, Calendar::Gregorian);
        if !(1..=9999).contains(&year) || day == 0 || length.is_none_or(|n| day > n) {
            return Err(SpaceWeatherError::new(0, "DATE", "invalid Gregorian day"));
        }
        Ok(Self { year, month, day })
    }

    pub fn year(self) -> i32 {
        self.year
    }
    pub fn month(self) -> u8 {
        self.month
    }
    pub fn day(self) -> u8 {
        self.day
    }

    fn parse(text: &str, line: usize) -> Result<Self, SpaceWeatherError> {
        let bad = || SpaceWeatherError::new(line, "DATE", "expected valid YYYY-MM-DD");
        if !text.is_ascii() || text.len() != 10 || &text[4..5] != "-" || &text[7..8] != "-" {
            return Err(bad());
        }
        if !text
            .as_bytes()
            .iter()
            .enumerate()
            .all(|(i, b)| i == 4 || i == 7 || b.is_ascii_digit())
        {
            return Err(bad());
        }
        Self::new(
            text[..4].parse().map_err(|_| bad())?,
            text[5..7].parse().map_err(|_| bad())?,
            text[8..].parse().map_err(|_| bad())?,
        )
        .map_err(|_| bad())
    }
}

/// Quality of the F10.7 columns, not a quality flag for all columns in a row.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FluxQualifier {
    Observed,
    Interpolated,
    Predicted45Day,
    PredictedMonthly,
}

/// Environment fields from one row. Kp retains its integer, tenths encoding.
///
/// Ancillary Bartels, CP, C9 and sunspot columns are not exposed or consumed.
/// Each F10.7 field is in sfu. Ap/ap are indices, not local magnetic fields.
#[derive(Debug, Clone, PartialEq)]
pub struct CelestrakDaily {
    pub date: ActivityDate,
    pub kp_tenths: [Option<u8>; 8],
    pub ap_3h: [Option<f64>; 8],
    pub ap_daily: Option<f64>,
    pub f107_observed_sfu: Option<f64>,
    pub f107_adjusted_sfu: Option<f64>,
    pub qualifier: FluxQualifier,
    pub observed_center81_sfu: Option<f64>,
    pub observed_last81_sfu: Option<f64>,
    pub adjusted_center81_sfu: Option<f64>,
    pub adjusted_last81_sfu: Option<f64>,
}

/// A parse or lookup failure. Line zero denotes an API input or lookup error.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SpaceWeatherError {
    pub line: usize,
    pub column: &'static str,
    pub message: String,
}
impl SpaceWeatherError {
    fn new(line: usize, column: &'static str, message: impl Into<String>) -> Self {
        Self {
            line,
            column,
            message: message.into(),
        }
    }
}
impl fmt::Display for SpaceWeatherError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "line {}, {}: {}", self.line, self.column, self.message)
    }
}
impl std::error::Error for SpaceWeatherError {}

/// Immutable, strictly date-ordered records. Missing days are not fabricated.
#[derive(Debug, Clone)]
pub struct CelestrakFile {
    records: Vec<CelestrakDaily>,
}

impl CelestrakFile {
    /// Parse the documented 31-column CSV. Unknown layouts are rejected.
    ///
    /// Empty cells are missing values. An unknown quality flag, invalid day,
    /// duplicate or backwards date, non-finite number, or negative physical
    /// field is an error. Long-term monthly predictions may contain gaps.
    pub fn parse(text: &str) -> Result<Self, SpaceWeatherError> {
        let mut lines = text
            .lines()
            .enumerate()
            .filter(|(_, line)| !line.trim().is_empty());
        let (number, header) = lines
            .next()
            .ok_or_else(|| SpaceWeatherError::new(1, "header", "empty CSV"))?;
        if header.trim().trim_start_matches('\u{feff}') != HEADER {
            return Err(SpaceWeatherError::new(
                number + 1,
                "header",
                "unsupported CSV columns or order",
            ));
        }
        let columns: Vec<_> = HEADER.split(',').collect();
        let mut records: Vec<CelestrakDaily> = Vec::new();
        for (number, line) in lines {
            let line_number = number + 1;
            if line.contains('"') {
                return Err(SpaceWeatherError::new(
                    line_number,
                    "row",
                    "quoted CSV fields are not supported",
                ));
            }
            let fields: Vec<_> = line.trim().split(',').map(str::trim).collect();
            if fields.len() != columns.len() {
                return Err(SpaceWeatherError::new(
                    line_number,
                    "row",
                    format!("expected 31 columns, found {}", fields.len()),
                ));
            }
            let date = ActivityDate::parse(fields[0], line_number)?;
            if records.last().is_some_and(|r| r.date >= date) {
                return Err(SpaceWeatherError::new(
                    line_number,
                    "DATE",
                    "dates must be strictly increasing",
                ));
            }
            let number = |index: usize, positive: bool| -> Result<Option<f64>, SpaceWeatherError> {
                let text = fields[index];
                if text.is_empty() {
                    return Ok(None);
                }
                let bad = || {
                    SpaceWeatherError::new(
                        line_number,
                        columns[index],
                        "expected a finite nonnegative number (flux must be positive)",
                    )
                };
                let value = text.parse::<f64>().map_err(|_| bad())?;
                if !value.is_finite() || value < 0.0 || (positive && value == 0.0) {
                    return Err(bad());
                }
                Ok(Some(value))
            };
            let mut kp_tenths = [None; 8];
            let mut ap_3h = [None; 8];
            for i in 0..8 {
                let cell = fields[3 + i];
                if !cell.is_empty() {
                    let value = cell.parse::<u8>().map_err(|_| {
                        SpaceWeatherError::new(
                            line_number,
                            columns[3 + i],
                            "invalid Kp tenths code",
                        )
                    })?;
                    if value > 90 {
                        return Err(SpaceWeatherError::new(
                            line_number,
                            columns[3 + i],
                            "expected Kp tenths code in 0..=90",
                        ));
                    }
                    kp_tenths[i] = Some(value);
                }
                ap_3h[i] = number(12 + i, false)?;
            }
            let qualifier = match fields[26] {
                "OBS" => FluxQualifier::Observed,
                "INT" => FluxQualifier::Interpolated,
                "PRD" => FluxQualifier::Predicted45Day,
                "PRM" => FluxQualifier::PredictedMonthly,
                _ => {
                    return Err(SpaceWeatherError::new(
                        line_number,
                        "F10.7_DATA_TYPE",
                        "unsupported flux qualifier",
                    ))
                }
            };
            records.push(CelestrakDaily {
                date,
                kp_tenths,
                ap_3h,
                ap_daily: number(20, false)?,
                f107_observed_sfu: number(24, true)?,
                f107_adjusted_sfu: number(25, true)?,
                qualifier,
                observed_center81_sfu: number(27, true)?,
                observed_last81_sfu: number(28, true)?,
                adjusted_center81_sfu: number(29, true)?,
                adjusted_last81_sfu: number(30, true)?,
            });
        }
        if records.is_empty() {
            return Err(SpaceWeatherError::new(
                1,
                "row",
                "CSV contains no data records",
            ));
        }
        Ok(Self { records })
    }

    pub fn records(&self) -> &[CelestrakDaily] {
        &self.records
    }

    /// Return only an exact UT day; gaps and out-of-coverage days are errors.
    pub fn on_date(&self, date: ActivityDate) -> Result<&CelestrakDaily, SpaceWeatherError> {
        self.records
            .binary_search_by_key(&date, |r| r.date)
            .map(|i| &self.records[i])
            .map_err(|_| SpaceWeatherError::new(0, "DATE", "no record for requested UT day"))
    }
}
