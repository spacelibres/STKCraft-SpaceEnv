//! ESA/ESOC SOLMAG daily and monthly activity files.
//!
//! The daily file (`fap_day.dat`) contains observed values from 1957 and a
//! forecast tail. Two Kp layouts occur: older rows carry eight two-character
//! tokens concatenated into one field, newer observed rows carry them as eight
//! separate fields, and the forecast tail repeats the placeholder `0-`.
//! Forecast rows are identified by the header's `last update` date, not by the
//! field layout.
//!
//! The monthly file (`fap_mon.dat`) carries observed and predicted 13-month
//! centred means with an error column; `-99.9` marks a missing entry.

use core::fmt;

/// One daily row.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolmagDaily {
    pub year: i32,
    pub month: u8,
    pub day: u8,
    pub f10_7: f64,
    pub f3m: f64,
    pub sunspot_number: f64,
    pub ap: f64,
    /// Eight three-hourly Kp values; `None` when the file carries the `0-`
    /// placeholder instead of a forecast.
    pub kp: Option<[f64; 8]>,
    pub forecast: bool,
}

/// The daily file with its header date.
#[derive(Debug, Clone, PartialEq)]
pub struct SolmagDailyFile {
    pub last_update: (i32, u8, u8),
    pub records: Vec<SolmagDaily>,
}

/// One monthly row of observed or predicted 13-month means.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolmagMonthly {
    pub year: i32,
    pub month: u8,
    pub sunspot_observed: Option<f64>,
    pub sunspot_predicted: Option<f64>,
    pub f10_7_observed: Option<f64>,
    pub f10_7_predicted: Option<f64>,
    pub f10_7_error: Option<f64>,
    pub aa_observed: Option<f64>,
    pub aa_predicted: Option<f64>,
    pub ap_observed: Option<f64>,
    pub ap_predicted: Option<f64>,
    pub ap_error: Option<f64>,
}

/// Failure while reading a SOLMAG file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SolmagError {
    pub line: usize,
    pub message: String,
}

impl fmt::Display for SolmagError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "line {}: {}", self.line, self.message)
    }
}

impl std::error::Error for SolmagError {}

impl SolmagError {
    fn new(line: usize, message: impl Into<String>) -> Self {
        Self {
            line,
            message: message.into(),
        }
    }
}

impl SolmagDailyFile {
    pub fn parse(text: &str) -> Result<Self, SolmagError> {
        let mut last_update = None;
        let mut records = Vec::new();

        for (number, raw) in text.lines().enumerate() {
            let line = number + 1;
            let trimmed = raw.trim();
            if trimmed.is_empty() {
                continue;
            }
            if trimmed.starts_with('#') {
                if last_update.is_none() {
                    if let Some((_, rest)) = trimmed.split_once("last update:") {
                        last_update = Some(parse_header_date(rest.trim(), line)?);
                    }
                }
                continue;
            }
            records.push(parse_daily_row(trimmed, line)?);
        }

        let last_update =
            last_update.ok_or_else(|| SolmagError::new(1, "missing 'last update' header"))?;
        for record in &mut records {
            record.forecast = (record.year, record.month, record.day) > last_update;
        }
        if records
            .windows(2)
            .any(|pair| date_key(pair[0]) > date_key(pair[1]))
        {
            return Err(SolmagError::new(1, "dates are not in order"));
        }
        Ok(Self {
            last_update,
            records,
        })
    }
}

impl SolmagMonthly {
    /// Parse `fap_mon.dat`. Lines with `-99.9` become `None`.
    pub fn parse(text: &str) -> Result<Vec<Self>, SolmagError> {
        let mut rows = Vec::new();
        for (number, raw) in text.lines().enumerate() {
            let line = number + 1;
            let trimmed = raw.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let fields: Vec<&str> = trimmed.split_whitespace().collect();
            if fields.len() != 12 {
                return Err(SolmagError::new(
                    line,
                    format!("expected 12 columns, found {}", fields.len()),
                ));
            }
            let month = fields[0]
                .parse::<u8>()
                .map_err(|_| SolmagError::new(line, "invalid month"))?;
            let year = fields[1]
                .parse::<i32>()
                .map_err(|_| SolmagError::new(line, "invalid year"))?;
            if !(1..=12).contains(&month) || year <= 0 {
                return Err(SolmagError::new(line, "month/year out of range"));
            }
            let value = |index: usize| -> Result<Option<f64>, SolmagError> {
                let parsed = fields[index].parse::<f64>().map_err(|_| {
                    SolmagError::new(line, format!("invalid number '{}'", fields[index]))
                })?;
                Ok(if parsed == -99.9 { None } else { Some(parsed) })
            };
            rows.push(Self {
                year,
                month,
                sunspot_observed: value(2)?,
                sunspot_predicted: value(3)?,
                f10_7_observed: value(4)?,
                f10_7_predicted: value(5)?,
                f10_7_error: value(6)?,
                aa_observed: value(7)?,
                aa_predicted: value(8)?,
                ap_observed: value(9)?,
                ap_predicted: value(10)?,
                ap_error: value(11)?,
            });
        }
        Ok(rows)
    }
}

fn parse_daily_row(line: &str, number: usize) -> Result<SolmagDaily, SolmagError> {
    let fields: Vec<&str> = line.split_whitespace().collect();
    if fields.len() < 6 {
        return Err(SolmagError::new(number, "row has too few fields"));
    }
    let (year, month, day) = parse_date(fields[0], number)?;
    let value = |index: usize| -> Result<f64, SolmagError> {
        fields[index]
            .parse::<f64>()
            .map_err(|_| SolmagError::new(number, format!("invalid number '{}'", fields[index])))
    };
    let (tokens, tail): (Vec<&str>, &[&str]) = if fields.len() == 6 {
        let kp = fields[5];
        if kp.len() != 16 {
            return Err(SolmagError::new(
                number,
                format!("Kp field has length {}, expected 16", kp.len()),
            ));
        }
        (
            kp.as_bytes()
                .chunks(2)
                .map(|chunk| std::str::from_utf8(chunk).expect("ASCII slice"))
                .collect(),
            &fields[6..],
        )
    } else if fields.len() == 13 {
        (fields[5..13].to_vec(), &fields[13..])
    } else {
        return Err(SolmagError::new(
            number,
            format!("unexpected field count {}", fields.len()),
        ));
    };
    if !tail.is_empty() {
        return Err(SolmagError::new(number, "unexpected trailing fields"));
    }

    let kp = if tokens.iter().all(|token| *token == "0-") {
        None
    } else {
        let mut values = [0.0; 8];
        for (slot, token) in values.iter_mut().zip(tokens) {
            *slot = parse_kp(token)
                .ok_or_else(|| SolmagError::new(number, format!("invalid Kp token '{token}'")))?;
        }
        Some(values)
    };

    Ok(SolmagDaily {
        year,
        month,
        day,
        f10_7: value(1)?,
        f3m: value(2)?,
        sunspot_number: value(3)?,
        ap: value(4)?,
        kp,
        forecast: false,
    })
}

/// Kp token such as `4o`, `4+`, `1-`, or a bare digit in recent rows.
/// The bare-digit form carries integer resolution only; it is not expanded.
fn parse_kp(token: &str) -> Option<f64> {
    let bytes = token.as_bytes();
    if bytes.len() == 1 && bytes[0].is_ascii_digit() {
        return Some(f64::from(bytes[0] - b'0'));
    }
    if bytes.len() != 2 || !bytes[0].is_ascii_digit() {
        return None;
    }
    let base = f64::from(bytes[0] - b'0');
    match bytes[1] {
        b'o' => Some(base),
        b'+' => Some(base + 1.0 / 3.0),
        b'-' if base > 0.0 => Some(base - 1.0 / 3.0),
        _ => None,
    }
}

fn parse_date(token: &str, line: usize) -> Result<(i32, u8, u8), SolmagError> {
    let parts: Vec<&str> = token.split('/').collect();
    if parts.len() != 3 {
        return Err(SolmagError::new(line, format!("invalid date '{token}'")));
    }
    let day = parts[0]
        .parse::<u8>()
        .map_err(|_| SolmagError::new(line, "invalid day"))?;
    let month = parts[1]
        .parse::<u8>()
        .map_err(|_| SolmagError::new(line, "invalid month"))?;
    let year = parts[2]
        .parse::<i32>()
        .map_err(|_| SolmagError::new(line, "invalid year"))?;
    if !(1..=31).contains(&day) || !(1..=12).contains(&month) || year <= 0 {
        return Err(SolmagError::new(line, "date out of range"));
    }
    Ok((year, month, day))
}

fn parse_header_date(token: &str, line: usize) -> Result<(i32, u8, u8), SolmagError> {
    let parts: Vec<&str> = token.split('-').collect();
    if parts.len() != 3 {
        return Err(SolmagError::new(line, "invalid 'last update' date"));
    }
    let day = parts[0]
        .parse::<u8>()
        .map_err(|_| SolmagError::new(line, "invalid update day"))?;
    let month = match parts[1].to_ascii_uppercase().as_str() {
        "JAN" => 1,
        "FEB" => 2,
        "MAR" => 3,
        "APR" => 4,
        "MAY" => 5,
        "JUN" => 6,
        "JUL" => 7,
        "AUG" => 8,
        "SEP" => 9,
        "OCT" => 10,
        "NOV" => 11,
        "DEC" => 12,
        _ => return Err(SolmagError::new(line, "invalid update month")),
    };
    let year = parts[2]
        .parse::<i32>()
        .map_err(|_| SolmagError::new(line, "invalid update year"))?;
    Ok((year, month, day))
}

fn date_key(record: SolmagDaily) -> (i32, u8, u8) {
    (record.year, record.month, record.day)
}
