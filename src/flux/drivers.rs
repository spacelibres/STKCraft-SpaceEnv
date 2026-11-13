//! Explicit F10.7 driver selection. See docs/MODELS.md.
//!
//! Lags are elapsed durations on the continuous time axis, applied before UTC
//! conversion. Interpolation and date/measurement policies are independent of
//! the raw reader. No missing value, gap or out-of-coverage time is substituted.
use super::{ActivityDate, CelestrakDaily, CelestrakFile, FluxQualifier, SpaceWeatherError};
use core::fmt;
use stkcraft_time::{
    calendar::{gregorian_to_jdn, jdn_to_gregorian, J2000_JDN},
    convert::{tai_to_utc, utc_to_tai},
    Calendar, Duration, Epoch, LeapSecondTable, TimeError, UtcDateTime,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum F107Measurement {
    Observed,
    Adjusted,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum F107Average {
    Centered81,
    Trailing81,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum F107Interpolation {
    Step,
    Linear,
}

/// A constant applicability time, or the observation time stated by CelesTrak.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum F107Anchor {
    /// UTC seconds after midnight, strictly less than 86400.
    UtcSeconds(u32),
    /// 17 UTC through 1991-05-31; 20 UTC from 1991-06-01.
    /// This is an explicit applicability policy, not a claim that every
    /// empirical atmosphere uses the product's observation time.
    CelestrakObservation,
}

/// Clock used for interpolation only; elapsed lags always use uniform time.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum F107Clock {
    /// Interpolate elapsed time between the anchors using the supplied LSK.
    UniformTime,
    /// STK-style civil days of 86400 s; positive leap seconds clamp at day end.
    Utc86400,
}

/// Complete, explicit F10.7 input policy. There is deliberately no global default.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct F107Policy {
    pub measurement: F107Measurement,
    pub average: F107Average,
    pub interpolation: F107Interpolation,
    pub anchor: F107Anchor,
    pub clock: F107Clock,
    pub daily_lag: Duration,
    pub mean_lag: Duration,
}

impl F107Policy {
    /// Compatibility timing preset with a 20 UTC anchor and fixed UTC-day clock.
    ///
    /// Daily lag is 86400 seconds and mean lag is zero. This is distinct from the
    /// NRL previous-calendar-day convention. Coverage and gap errors remain explicit.
    pub fn stk10_msis(
        measurement: F107Measurement,
        average: F107Average,
        interpolation: F107Interpolation,
    ) -> Self {
        Self {
            measurement,
            average,
            interpolation,
            anchor: F107Anchor::UtcSeconds(72_000),
            clock: F107Clock::Utc86400,
            daily_lag: Duration::from_parts(86_400, 0),
            mean_lag: Duration::from_parts(0, 0),
        }
    }

    fn validate(self) -> Result<(), DriverError> {
        if matches!(self.anchor,F107Anchor::UtcSeconds(s) if s>=86400) {
            return Err(DriverError::InvalidPolicy(
                "UTC anchor must be below 86400 seconds",
            ));
        }
        if self.daily_lag.signum() < 0 || self.mean_lag.signum() < 0 {
            return Err(DriverError::InvalidPolicy("lags must be nonnegative"));
        }
        Ok(())
    }
}

/// Selected value in sfu and its actual source endpoints.
///
/// Exact knots and step samples use the same source date/quality at both ends
/// with weight zero. Linear samples retain both qualities, even if they differ.
/// Qualities are the source rows' daily-flux qualifiers: they do not certify
/// that every contributing day in an 81-day mean was observed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct F107Sample {
    pub value_sfu: f64,
    pub lower_date: ActivityDate,
    pub upper_date: ActivityDate,
    pub lower_quality: FluxQualifier,
    pub upper_quality: FluxQualifier,
    pub weight: f64,
}

/// Both driver values, policy and distinct lagged evaluation epochs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct F107Drivers {
    pub daily: F107Sample,
    pub mean81: F107Sample,
    pub policy: F107Policy,
    pub requested_epoch: Epoch,
    pub daily_epoch: Epoch,
    pub mean_epoch: Epoch,
}

#[derive(Debug)]
pub enum DriverError {
    InvalidPolicy(&'static str),
    EpochOverflow,
    Time(TimeError),
    Data(SpaceWeatherError),
    MissingValue {
        date: ActivityDate,
        column: &'static str,
    },
    Numeric(&'static str),
}
impl fmt::Display for DriverError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidPolicy(s) => write!(f, "invalid F10.7 policy: {s}"),
            Self::EpochOverflow => f.write_str("F10.7 lag overflows epoch range"),
            Self::Time(e) => write!(f, "F10.7 time conversion: {e}"),
            Self::Data(e) => write!(f, "F10.7 source data: {e}"),
            Self::MissingValue { date, column } => write!(
                f,
                "missing {column} on {:04}-{:02}-{:02}",
                date.year(),
                date.month(),
                date.day()
            ),
            Self::Numeric(s) => write!(f, "F10.7 numeric error: {s}"),
        }
    }
}
impl std::error::Error for DriverError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Time(e) => Some(e),
            Self::Data(e) => Some(e),
            _ => None,
        }
    }
}
impl From<TimeError> for DriverError {
    fn from(e: TimeError) -> Self {
        Self::Time(e)
    }
}
impl From<SpaceWeatherError> for DriverError {
    fn from(e: SpaceWeatherError) -> Self {
        Self::Data(e)
    }
}

fn jd(d: ActivityDate) -> i64 {
    gregorian_to_jdn(d.year(), d.month(), d.day())
}
pub(super) fn shift(d: ActivityDate, offset: i64) -> Result<ActivityDate, DriverError> {
    let (y, m, day) = jdn_to_gregorian(jd(d) + offset);
    Ok(ActivityDate::new(y, m, day)?)
}
fn anchor(d: ActivityDate, policy: F107Anchor) -> u32 {
    match policy {
        F107Anchor::UtcSeconds(s) => s,
        F107Anchor::CelestrakObservation => {
            if (d.year(), d.month(), d.day()) < (1991, 6, 1) {
                61200
            } else {
                72000
            }
        }
    }
}
fn civil(d: ActivityDate, s: u32) -> UtcDateTime {
    UtcDateTime::new(
        d.year(),
        d.month(),
        d.day(),
        (s / 3600) as u8,
        ((s % 3600) / 60) as u8,
        (s % 60) as f64,
    )
}
pub(super) fn utc(epoch: Epoch, lsk: &LeapSecondTable) -> Result<UtcDateTime, DriverError> {
    // Reject unbounded Epoch values before calling a calendar API. The margin
    // permits every i32 leap-table offset; the resulting UTC date is checked
    // against ActivityDate's actual supported year range below.
    let min = (gregorian_to_jdn(1, 1, 1) - J2000_JDN) * 86400 - i64::from(i32::MAX);
    let max = (gregorian_to_jdn(10000, 1, 1) - J2000_JDN) * 86400 + i64::from(i32::MAX);
    if epoch.sec() < min || epoch.sec() > max {
        return Err(DriverError::Time(TimeError::UtcOutOfRange));
    }
    Ok(tai_to_utc(epoch, Calendar::Gregorian, lsk)?)
}
fn value(row: &CelestrakDaily, p: F107Policy, mean: bool) -> Result<f64, DriverError> {
    let (v, column) = match (p.measurement, mean, p.average) {
        (F107Measurement::Observed, false, _) => (row.f107_observed_sfu, "F10.7_OBS"),
        (F107Measurement::Adjusted, false, _) => (row.f107_adjusted_sfu, "F10.7_ADJ"),
        (F107Measurement::Observed, true, F107Average::Centered81) => {
            (row.observed_center81_sfu, "F10.7_OBS_CENTER81")
        }
        (F107Measurement::Observed, true, F107Average::Trailing81) => {
            (row.observed_last81_sfu, "F10.7_OBS_LAST81")
        }
        (F107Measurement::Adjusted, true, F107Average::Centered81) => {
            (row.adjusted_center81_sfu, "F10.7_ADJ_CENTER81")
        }
        (F107Measurement::Adjusted, true, F107Average::Trailing81) => {
            (row.adjusted_last81_sfu, "F10.7_ADJ_LAST81")
        }
    };
    v.ok_or(DriverError::MissingValue {
        date: row.date,
        column,
    })
}

impl CelestrakFile {
    /// Sample only daily F10.7, applying daily_lag and requiring no mean column.
    /// The same coverage, anchor and quality rules as sample_f107 apply.
    pub fn sample_daily_f107(
        &self,
        epoch: Epoch,
        lsk: &LeapSecondTable,
        policy: F107Policy,
    ) -> Result<F107Sample, DriverError> {
        policy.validate()?;
        let selected = epoch
            .checked_sub(policy.daily_lag)
            .ok_or(DriverError::EpochOverflow)?;
        self.sample_component(selected, lsk, policy, false)
    }

    /// Sample only the selected 81-day file mean, requiring no daily-flux column.
    /// mean_lag is applied before UTC conversion; no mean is recomputed.
    pub fn sample_mean81_f107(
        &self,
        epoch: Epoch,
        lsk: &LeapSecondTable,
        policy: F107Policy,
    ) -> Result<F107Sample, DriverError> {
        policy.validate()?;
        let selected = epoch
            .checked_sub(policy.mean_lag)
            .ok_or(DriverError::EpochOverflow)?;
        self.sample_component(selected, lsk, policy, true)
    }

    /// Select daily F10.7 and one file-provided 81-day mean in sfu.
    ///
    /// Linear sampling needs consecutive calendar-day records, except at an
    /// exact knot. Step sampling holds a row only until the next calendar day's
    /// anchor, even at the end of a file. No monthly forecast gaps are bridged.
    /// The supplied leap table is the only authority for UTC conversion.
    pub fn sample_f107(
        &self,
        epoch: Epoch,
        lsk: &LeapSecondTable,
        policy: F107Policy,
    ) -> Result<F107Drivers, DriverError> {
        policy.validate()?;
        let daily_epoch = epoch
            .checked_sub(policy.daily_lag)
            .ok_or(DriverError::EpochOverflow)?;
        let mean_epoch = epoch
            .checked_sub(policy.mean_lag)
            .ok_or(DriverError::EpochOverflow)?;
        let daily = self.sample_component(daily_epoch, lsk, policy, false)?;
        let mean81 = self.sample_component(mean_epoch, lsk, policy, true)?;
        Ok(F107Drivers {
            daily,
            mean81,
            policy,
            requested_epoch: epoch,
            daily_epoch,
            mean_epoch,
        })
    }

    fn sample_component(
        &self,
        epoch: Epoch,
        lsk: &LeapSecondTable,
        p: F107Policy,
        mean: bool,
    ) -> Result<F107Sample, DriverError> {
        let t = utc(epoch, lsk)?;
        let today = ActivityDate::new(t.year, t.month, t.day)?;
        let seconds = f64::from(t.hour) * 3600.0 + f64::from(t.minute) * 60.0 + t.second;
        let lower = if seconds < f64::from(anchor(today, p.anchor)) {
            shift(today, -1)?
        } else {
            today
        };
        let row = self.on_date(lower)?;
        let lo = value(row, p, mean)?;
        let lower_time = anchor(lower, p.anchor);
        let exact = today == lower && seconds == f64::from(lower_time);
        if p.interpolation == F107Interpolation::Step || exact {
            return Ok(F107Sample {
                value_sfu: lo,
                lower_date: lower,
                upper_date: lower,
                lower_quality: row.qualifier,
                upper_quality: row.qualifier,
                weight: 0.0,
            });
        }
        let upper = shift(lower, 1)?;
        let next = self.on_date(upper)?;
        let hi = value(next, p, mean)?;
        let upper_time = anchor(upper, p.anchor);
        let (elapsed, span) = match p.clock {
            F107Clock::UniformTime => {
                let a = utc_to_tai(&civil(lower, lower_time), Calendar::Gregorian, lsk)?;
                let b = utc_to_tai(&civil(upper, upper_time), Calendar::Gregorian, lsk)?;
                ((epoch - a).seconds_f64(), (b - a).seconds_f64())
            }
            F107Clock::Utc86400 => (
                (jd(today) - jd(lower)) as f64 * 86400.0 + seconds.min(86400.0)
                    - f64::from(lower_time),
                86400.0 + f64::from(upper_time) - f64::from(lower_time),
            ),
        };
        let weight = elapsed / span;
        if !weight.is_finite() || !(0.0..=1.0).contains(&weight) || span <= 0.0 {
            return Err(DriverError::Numeric(
                "invalid interpolation interval or weight",
            ));
        }
        let interpolated = if weight == 0.0 {
            lo
        } else if weight == 1.0 {
            hi
        } else {
            // Scaled convex interpolation avoids overflow and intermediate
            // underflow, and clamps only rounding outside the endpoint range.
            let scale = lo.max(hi);
            let scaled = (lo / scale * (1.0 - weight) + hi / scale * weight).clamp(0.0, 1.0);
            (scale * scaled).clamp(lo.min(hi), scale)
        };
        Ok(F107Sample {
            value_sfu: interpolated,
            lower_date: lower,
            upper_date: upper,
            lower_quality: row.qualifier,
            upper_quality: next.qualifier,
            weight,
        })
    }
}
