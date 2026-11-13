//! Time adapters built on `stkcraft-time`.
//!
//! Main geomagnetic models take decimal years in UTC, without leap seconds.
//! The conversion from a civil UTC date belongs here rather than in each
//! magnetic model, so that calendar rules are owned by `stkcraft-time`.

use stkcraft_time::calendar::{self, Calendar};
use stkcraft_time::UtcDateTime;

/// Failure to interpret a civil UTC value as a decimal year.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct InvalidUtcDate;

impl core::fmt::Display for InvalidUtcDate {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "UTC date is outside the supported calendar range")
    }
}

impl std::error::Error for InvalidUtcDate {}

/// Decimal year in UTC, the time argument used by IGRF and WMM.
///
/// A leap second (`second >= 60`) is accepted and treated as the end of the
/// day; the models ignore leap seconds.
pub fn decimal_year_utc(utc: &UtcDateTime) -> Result<f64, InvalidUtcDate> {
    let days_in_month =
        calendar::days_in_month(utc.year, utc.month, Calendar::Gregorian).ok_or(InvalidUtcDate)?;
    if utc.day == 0 || utc.day > days_in_month || utc.hour > 23 || utc.minute > 59 {
        return Err(InvalidUtcDate);
    }
    if !(0.0..61.0).contains(&utc.second) {
        return Err(InvalidUtcDate);
    }

    let start_of_year = calendar::gregorian_to_jdn(utc.year, 1, 1);
    let today = calendar::gregorian_to_jdn(utc.year, utc.month, utc.day);
    let day_of_year = (today - start_of_year + 1) as f64;
    let days_in_year = if calendar::is_gregorian_leap(utc.year) {
        366.0
    } else {
        365.0
    };
    let fraction = (utc.hour as f64 * 3600.0 + utc.minute as f64 * 60.0 + utc.second) / 86400.0;

    Ok(utc.year as f64 + (day_of_year - 1.0 + fraction) / days_in_year)
}
