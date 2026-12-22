//! A fixed-state geocentric solar magnetospheric basis from explicit ECEF axes.
/// Invalid or nearly collinear directions cannot define a stable GSM basis.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GsmFrameError;

impl std::fmt::Display for GsmFrameError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("directions cannot define a stable GSM frame")
    }
}
impl std::error::Error for GsmFrameError {}
/// Right-handed GSM basis. X points toward the Sun, Z is the north dipole
/// direction projected perpendicular to X, and Y = Z cross X. This is GSM,
/// not the solar-wind-aberrated GSW frame. No ephemeris is inferred.
#[derive(Debug, Clone, Copy)]
pub struct GsmFrame {
    axes: [[f64; 3]; 3],
    tilt_rad: f64,
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn unit(a: [f64; 3]) -> Result<[f64; 3], GsmFrameError> {
    let n = a[0].hypot(a[1]).hypot(a[2]);
    if !n.is_finite() || n == 0. {
        return Err(GsmFrameError);
    }
    Ok(a.map(|v| v / n))
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
impl GsmFrame {
    /// Both directions must be Earth-fixed and describe the same physical state.
    /// North means the northern geomagnetic pole axis, not the dipole moment.
    pub fn new(sun_ecef: [f64; 3], north_dipole_ecef: [f64; 3]) -> Result<Self, GsmFrameError> {
        let x = unit(sun_ecef)?;
        let n = unit(north_dipole_ecef)?;
        let y0 = cross(n, x);
        if dot(y0, y0) < 1e-24 {
            return Err(GsmFrameError);
        }
        let y = unit(y0)?;
        let z = cross(x, y);
        let tilt_rad = dot(n, x).atan2(dot(n, z));
        Ok(Self {
            axes: [x, y, z],
            tilt_rad,
        })
    }
    /// Rotate Cartesian components without changing their units.
    pub fn to_gsm(&self, ecef: [f64; 3]) -> [f64; 3] {
        self.axes.map(|a| dot(a, ecef))
    }
    /// Inverse rotation; units are preserved.
    pub fn to_ecef(&self, gsm: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|i| (0..3).map(|j| self.axes[j][i] * gsm[j]).sum())
    }
    /// Positive when the northern dipole axis tilts toward the Sun; radians.
    pub fn dipole_tilt_rad(&self) -> f64 {
        self.tilt_rad
    }
    /// GSM X/Y/Z unit axes expressed in ECEF coordinates.
    pub fn axes_ecef(&self) -> [[f64; 3]; 3] {
        self.axes
    }
}

/// Source components retained in ECEF, all in tesla.
#[derive(Debug, Clone, Copy)]
pub struct CombinedField {
    pub internal_ecef_t: [f64; 3],
    pub external_ecef_t: [f64; 3],
    pub total_ecef_t: [f64; 3],
}
#[derive(Debug, Clone, PartialEq)]
pub enum CombinedFieldError<E> {
    Internal(super::MagneticError),
    External(E),
    NonFiniteExternal,
}
impl<E: std::fmt::Display> std::fmt::Display for CombinedFieldError<E> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Internal(e) => write!(f, "internal magnetic field: {e}"),
            Self::External(e) => write!(f, "external magnetic field: {e}"),
            Self::NonFiniteExternal => f.write_str("combined magnetic field is not finite"),
        }
    }
}
impl<E: std::error::Error + 'static> std::error::Error for CombinedFieldError<E> {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Internal(e) => Some(e),
            Self::External(e) => Some(e),
            Self::NonFiniteExternal => None,
        }
    }
}
impl super::MagneticModel {
    /// Combine the internal harmonic field with an external-only GSM callback.
    /// Callback positions use Re=6371.2 km and output vectors use nT. The caller
    /// must keep frame, dipole tilt, coefficient epoch and drivers consistent.
    /// This method supplies no default external model and fills no missing data.
    pub fn with_external_field_ecef<E, F: FnMut([f64; 3]) -> Result<[f64; 3], E>>(
        &self,
        year: f64,
        position_m: [f64; 3],
        frame: &GsmFrame,
        mut external: F,
    ) -> Result<CombinedField, CombinedFieldError<E>> {
        let internal_ecef_t = self
            .internal_field_ecef(year, position_m)
            .map_err(CombinedFieldError::Internal)?;
        let position = frame.to_gsm(position_m.map(|v| v / 6_371_200.));
        let ext = external(position).map_err(CombinedFieldError::External)?;
        if ext.iter().any(|v| !v.is_finite()) {
            return Err(CombinedFieldError::NonFiniteExternal);
        }
        let external_ecef_t = frame.to_ecef(ext.map(|v| v * 1e-9));
        let total_ecef_t = std::array::from_fn(|i| internal_ecef_t[i] + external_ecef_t[i]);
        if total_ecef_t.iter().any(|v| !v.is_finite()) {
            return Err(CombinedFieldError::NonFiniteExternal);
        }
        Ok(CombinedField {
            internal_ecef_t,
            external_ecef_t,
            total_ecef_t,
        })
    }
}
