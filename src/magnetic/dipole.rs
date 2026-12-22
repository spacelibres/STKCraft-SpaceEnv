use super::MagneticError;
use std::fmt;

/// Errors evaluating a centered dipole.
#[derive(Debug, Clone, PartialEq)]
pub enum DipoleError {
    /// Invalid radius or Gauss coefficients.
    InvalidParameters,
    /// Position is zero or nonfinite.
    InvalidPosition,
    /// Dipole coordinates are undefined on the magnetic axis.
    UndefinedCoordinates,
    /// A nonzero result is outside the floating point range.
    Unrepresentable,
    /// Coefficient model date validation failed.
    Magnetic(MagneticError),
}
impl fmt::Display for DipoleError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameters => write!(f, "invalid dipole parameters"),
            Self::InvalidPosition => write!(f, "invalid dipole position"),
            Self::UndefinedCoordinates => {
                write!(f, "dipole coordinates undefined on magnetic axis")
            }
            Self::Unrepresentable => write!(f, "dipole result is not representable"),
            Self::Magnetic(e) => write!(f, "magnetic model: {e}"),
        }
    }
}
impl std::error::Error for DipoleError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Magnetic(e) => Some(e),
            _ => None,
        }
    }
}
/// Centered magnetic dipole defined by degree-one Gauss coefficients.
#[derive(Debug, Clone, Copy)]
pub struct CenteredDipole {
    radius: f64,
    c: [f64; 3],
    axis: [f64; 3],
}
/// Coordinates of a point in centered-dipole geometry.
#[derive(Debug, Clone, Copy)]
pub struct DipoleCoordinates {
    /// Magnetic latitude in radians.
    pub magnetic_latitude_rad: f64,
    /// Equatorial field-line radius in reference radii.
    pub l_shell: f64,
    /// Field magnitude relative to the equatorial field on the same line.
    pub b_over_beq: f64,
}
fn unit(v: [f64; 3]) -> Option<([f64; 3], f64)> {
    if v.iter().any(|x| !x.is_finite()) {
        return None;
    }
    let s = v.iter().fold(0.0_f64, |a, x| a.max(x.abs()));
    if !s.is_finite() || s == 0.0 {
        return None;
    }
    let w = v.map(|x| x / s);
    let n = w[0].hypot(w[1]).hypot(w[2]);
    Some((w.map(|x| x / n), s.ln() + n.ln()))
}
fn checked(x: f64) -> Result<f64, DipoleError> {
    if x.is_finite() && x != 0.0 {
        Ok(x)
    } else {
        Err(DipoleError::Unrepresentable)
    }
}
impl CenteredDipole {
    /// Unit ECEF direction toward the northern geomagnetic dipole pole.
    /// This is opposite to the physical dipole moment and defines GSM north.
    pub fn north_axis_ecef(&self) -> [f64; 3] {
        self.axis
    }

    /// Construct from reference radius in metres and degree-one coefficients in tesla.
    pub fn from_gauss(
        radius_m: f64,
        g10_t: f64,
        g11_t: f64,
        h11_t: f64,
    ) -> Result<Self, DipoleError> {
        let c = [g11_t, h11_t, g10_t];
        if !radius_m.is_finite() || radius_m <= 0.0 {
            return Err(DipoleError::InvalidParameters);
        }
        let (u, _) = unit(c).ok_or(DipoleError::InvalidParameters)?;
        Ok(Self {
            radius: radius_m,
            c,
            axis: u.map(|x| -x),
        })
    }
    /// Evaluate the ECEF field in tesla at a position in metres.
    pub fn field_ecef(&self, p: [f64; 3]) -> Result<[f64; 3], DipoleError> {
        let (u, logr) = unit(p).ok_or(DipoleError::InvalidPosition)?;
        let scale = 3.0 * (self.radius.ln() - logr);
        let mut out = [0.0; 3];
        for i in 0..3 {
            let mut terms = Vec::new();
            for j in 0..3 {
                let weight = 3.0 * u[i] * u[j] - if i == j { 1.0 } else { 0.0 };
                if self.c[j] == 0.0 {
                    continue;
                }
                if weight != 0.0 {
                    terms.push((
                        self.c[j].abs().ln() + weight.abs().ln(),
                        self.c[j].signum() * weight.signum(),
                        self.c[j] * weight,
                    ));
                } else if i != j && u[i] != 0.0 && u[j] != 0.0 {
                    terms.push((
                        self.c[j].abs().ln() + 3.0_f64.ln() + u[i].abs().ln() + u[j].abs().ln(),
                        self.c[j].signum() * u[i].signum() * u[j].signum(),
                        0.0,
                    ));
                }
            }
            terms.sort_by(|a, b| b.0.total_cmp(&a.0));
            let radial = (self.radius / p[0].hypot(p[1]).hypot(p[2])).powi(3);
            let direct = terms.iter().map(|t| t.2).sum::<f64>();
            let safe = terms.iter().all(|t| t.2.is_finite() && t.2 != 0.0) && direct.is_finite();
            if safe {
                if direct == 0.0 {
                    out[i] = 0.0;
                } else if radial.is_finite()
                    && radial != 0.0
                    && (direct * radial).is_finite()
                    && direct * radial != 0.0
                {
                    out[i] = direct * radial;
                } else {
                    out[i] = checked((direct.abs().ln() + scale).exp())?.copysign(direct);
                }
            } else if !terms.is_empty() {
                // Combine comparable terms first, allowing large opposite terms to cancel.
                let mut acc: Option<(f64, f64)> = None;
                for (log, sign, _) in terms {
                    acc = match acc {
                        None => Some((log, sign)),
                        Some((old, os)) => {
                            let m = old.max(log);
                            let v = os * (old - m).exp() + sign * (log - m).exp();
                            if v == 0.0 {
                                None
                            } else {
                                Some((m + v.abs().ln(), v.signum()))
                            }
                        }
                    };
                }
                if let Some((log, sign)) = acc {
                    out[i] = checked((log + scale).exp())?.copysign(sign);
                }
            }
        }
        Ok(out)
    }
    /// Evaluate dipole latitude, L and field ratio; undefined on the axis.
    pub fn coordinates(&self, p: [f64; 3]) -> Result<DipoleCoordinates, DipoleError> {
        let (u, logr) = unit(p).ok_or(DipoleError::InvalidPosition)?;
        let a = self.axis;
        let sin = u[0] * a[0] + u[1] * a[1] + u[2] * a[2];
        let cross = [
            u[1] * a[2] - u[2] * a[1],
            u[2] * a[0] - u[0] * a[2],
            u[0] * a[1] - u[1] * a[0],
        ];
        let cos = cross[0].hypot(cross[1]).hypot(cross[2]);
        if cos == 0.0 {
            return Err(DipoleError::UndefinedCoordinates);
        }
        Ok(DipoleCoordinates {
            magnetic_latitude_rad: sin.atan2(cos),
            l_shell: checked((logr - self.radius.ln() - 2.0 * cos.ln()).exp())?,
            b_over_beq: checked((0.5 * (1.0 + 3.0 * sin * sin).ln() - 6.0 * cos.ln()).exp())?,
        })
    }
}
