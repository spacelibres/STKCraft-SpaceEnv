//! Main geomagnetic field models.
//!
//! Two coefficient layouts are supported: the IGRF multi-epoch `COF` file and
//! the WMM single-epoch `COF` file. Both carry Schmidt semi-normalised Gauss
//! coefficients. Evaluation returns the geodetic north, east and down
//! components in tesla.
//!
//! Conventions, all taken from the model definitions:
//!
//! * geodetic input on the WGS84 ellipsoid (`a = 6378.137 km`, `1/f = 298.257223563`);
//! * spherical-harmonic reference radius `6371.2 km`;
//! * decimal year as the time argument, without leap seconds;
//! * linear interpolation between five-year epochs, then published secular
//!   variation for dates after the last epoch;
//! * no silent clamping: dates, heights and latitudes outside the stated range
//!   return an error.

mod cof;
mod field;

pub use cof::{MagneticModel, ModelFormat, ParseError};
pub use field::{Field, Geodetic, MagneticError};

/// WGS84 semi-major axis, km.
pub const WGS84_A_KM: f64 = 6378.137;
/// WGS84 reciprocal flattening.
pub const WGS84_INV_F: f64 = 298.257223563;
/// Spherical-harmonic reference radius used by IGRF and WMM, km.
pub const REFERENCE_RADIUS_KM: f64 = 6371.2;

mod dipole;
pub use dipole::{CenteredDipole, DipoleCoordinates, DipoleError};

mod trace;
pub use trace::{
    trace_field_line, FieldLine, FieldLineSample, TraceConfig, TraceDirection, TraceError,
    TraceStop,
};

mod gsm;
pub use gsm::{CombinedField, CombinedFieldError, GsmFrame, GsmFrameError};

mod boundary;
pub use boundary::{BoundaryError, Jelinek2012BowShock, Shue1998};

mod t96;
pub use t96::{T96Error, T96Input, T96};
