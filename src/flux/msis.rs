//! NRLMSISE-00 geomagnetic history assembly.
//!
//! AP(7) layout: daily, current 3h, 3h/6h/9h earlier,
//! means at 12..33h and 36..57h. Definition: nrlmsise00.f, GTD7 input
//! documentation, lines 65..75 in the registered reference distribution.
//! This is input assembly, not an atmospheric model or a lag policy.
use super::{ActivityDate, CelestrakFile, DriverError, FluxQualifier, SpaceWeatherError};
use stkcraft_time::calendar::{gregorian_to_jdn, jdn_to_gregorian};
use stkcraft_time::{Epoch, LeapSecondTable};

/// Activity inputs for NRLMSISE-00's SW(9)=-1 history path, not a density model.
///
/// The author specifies observed flux at the actual Sun-Earth distance,
/// previous UTC calendar day for daily F10.7, current date for its centered
/// 81-day file mean, and AP(7). No fixed elapsed-day lag or 20 UTC anchor is
/// substituted. Geometry and all atmosphere-model switches remain caller inputs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Nrlmsise00HistoryInputs {
    pub daily_f107_sfu: f64,
    pub mean81_f107_sfu: f64,
    pub ap: [f64; 7],
    pub epoch: Epoch,
    pub current_date: ActivityDate,
    pub daily_f107_date: ActivityDate,
    pub daily_quality: FluxQualifier,
    /// Current row's daily-flux qualifier, not the quality of all 81 days.
    pub mean_row_quality: FluxQualifier,
}

fn missing(message: impl Into<String>) -> SpaceWeatherError {
    SpaceWeatherError {
        line: 0,
        column: "AP history",
        message: message.into(),
    }
}

impl CelestrakFile {
    /// Assemble the author's observed-flux, previous-calendar-day history inputs.
    ///
    /// No missing index is replaced, and no forecast is silently substituted
    /// for an observation. Existing forecast records may be selected; their
    /// quality is retained for the caller to accept or reject. The model's
    /// below-80-km constant-input recommendation is not applied here because
    /// this data assembly accepts no altitude and does not evaluate density.
    pub fn nrlmsise00_history_inputs(
        &self,
        epoch: Epoch,
        lsk: &LeapSecondTable,
    ) -> Result<Nrlmsise00HistoryInputs, DriverError> {
        let t = super::drivers::utc(epoch, lsk)?;
        let current_date = ActivityDate::new(t.year, t.month, t.day)?;
        let daily_f107_date = super::drivers::shift(current_date, -1)?;
        let previous = self.on_date(daily_f107_date)?;
        let current = self.on_date(current_date)?;
        let daily_f107_sfu = previous
            .f107_observed_sfu
            .ok_or(DriverError::MissingValue {
                date: daily_f107_date,
                column: "F10.7_OBS",
            })?;
        let mean81_f107_sfu = current
            .observed_center81_sfu
            .ok_or(DriverError::MissingValue {
                date: current_date,
                column: "F10.7_OBS_CENTER81",
            })?;
        let ap = self.msise00_ap_history(current_date, t.hour / 3)?;
        Ok(Nrlmsise00HistoryInputs {
            daily_f107_sfu,
            mean81_f107_sfu,
            ap,
            epoch,
            current_date,
            daily_f107_date,
            daily_quality: previous.qualifier,
            mean_row_quality: current.qualifier,
        })
    }

    /// Assemble the seven NRLMSISE-00 AP slots for an explicit UT day and bin.
    ///
    /// Bin 0 is 00:00..03:00 UT, bin 7 is 21:00..24:00. The caller supplies
    /// the already selected time; no lag or calendar-day rounding is applied.
    /// Twenty consecutive three-hour values through 57 hours earlier are
    /// required. Missing days or any required index fail; no zero or daily
    /// substitute is used. The F10.7 quality flag is not used as an Ap flag.
    pub fn msise00_ap_history(
        &self,
        date: ActivityDate,
        bin: u8,
    ) -> Result<[f64; 7], SpaceWeatherError> {
        if bin >= 8 {
            return Err(missing("three-hour bin must be in 0..=7"));
        }
        let daily = self
            .on_date(date)?
            .ap_daily
            .ok_or_else(|| missing("daily Ap is absent"))?;
        let jdn = gregorian_to_jdn(date.year(), date.month(), date.day());
        let mut history = [0.0; 20];
        for (lag, value) in history.iter_mut().enumerate() {
            let relative = i64::from(bin) - lag as i64;
            let (year, month, day) = jdn_to_gregorian(jdn + relative.div_euclid(8));
            let previous = ActivityDate::new(year, month, day)?;
            let slot = relative.rem_euclid(8) as usize;
            *value = self.on_date(previous)?.ap_3h[slot].ok_or_else(|| {
                missing(format!(
                    "missing ap at {year:04}-{month:02}-{day:02}, bin {slot}"
                ))
            })?;
        }
        // Divide first to avoid overflowing a sum of finite, nonnegative values.
        let mean12 = history[4..12].iter().map(|x| x / 8.0).sum::<f64>();
        let mean36 = history[12..20].iter().map(|x| x / 8.0).sum::<f64>();
        if !mean12.is_finite() || !mean36.is_finite() {
            return Err(missing("mean of Ap history is not representable"));
        }
        Ok([
            daily, history[0], history[1], history[2], history[3], mean12, mean36,
        ])
    }
}
