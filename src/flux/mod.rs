//! Solar and geomagnetic activity drivers.
//!
//! The first implemented reader covers the ESA/ESOC SOLMAG daily and monthly
//! activity files. Observed and predicted values stay distinct; Kp keeps its
//! original third-of-a-unit encoding.

mod celestrak;
mod drivers;
mod msis;
mod solmag;

pub use celestrak::{
    ActivityDate, CelestrakDaily, CelestrakFile, FluxQualifier, SpaceWeatherError,
};

pub use drivers::{
    DriverError, F107Anchor, F107Average, F107Clock, F107Drivers, F107Interpolation,
    F107Measurement, F107Policy, F107Sample,
};

pub use msis::Nrlmsise00HistoryInputs;

pub use solmag::{SolmagDaily, SolmagDailyFile, SolmagError, SolmagMonthly};
