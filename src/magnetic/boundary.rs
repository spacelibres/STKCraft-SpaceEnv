//! Statistical boundary geometry, independent of any magnetic-field provider.
//! Distances are dimensionless Earth radii. The caller supplies the aberrated
//! upstream axis and the physical Earth-radius convention when placing points.

/// Rejected driver, angle or floating-point result. Inputs are never clamped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BoundaryError;

impl std::fmt::Display for BoundaryError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("statistical boundary input or result outside supported domain")
    }
}

impl std::error::Error for BoundaryError {}

/// Shue et al. (1998), DOI 10.1029/98JA01103, equations 1, 10 and 11.
/// This interface adopts the conservative driver policy recommended by
/// the 2020 assessment DOI 10.1029/2019JA027289: 0.5 < P < 8 nPa and
/// -15 < GSM Bz < 10 nT. This is not a universal accuracy guarantee.
#[derive(Debug, Clone, Copy)]
pub struct Shue1998 {
    nose_re: f64,
    alpha: f64,
}
impl Shue1998 {
    /// Dynamic pressure in nPa and unmodified upstream GSM Bz in nT.
    pub fn new(pressure_npa: f64, bz_nt: f64) -> Result<Self, BoundaryError> {
        if !pressure_npa.is_finite()
            || !(0.5 < pressure_npa && pressure_npa < 8.)
            || !bz_nt.is_finite()
            || !(-15. < bz_nt && bz_nt < 10.)
        {
            return Err(BoundaryError);
        }
        Ok(Self {
            nose_re: (10.22 + 1.29 * (0.184 * (bz_nt + 8.14)).tanh())
                * pressure_npa.powf(-1. / 6.6),
            alpha: (0.58 - 0.007 * bz_nt) * (1. + 0.024 * pressure_npa.ln()),
        })
    }
    /// Nose distance from Earth centre, in Earth radii.
    pub fn nose_re(self) -> f64 {
        self.nose_re
    }
    /// Dimensionless tail-flaring exponent.
    pub fn flaring(self) -> f64 {
        self.alpha
    }
    /// Radial distance at polar angle from the aberrated sunward axis, radians.
    /// The exact antisolar ray has no finite intersection and is rejected.
    /// Far-tail evaluation is a mathematical extension, not validated topology.
    pub fn radius_re(self, theta_rad: f64) -> Result<f64, BoundaryError> {
        if !theta_rad.is_finite() || !(0. ..std::f64::consts::PI).contains(&theta_rad) {
            return Err(BoundaryError);
        }
        // 2/(1+cos(theta)) = sec(theta/2)^2 avoids cancellation near pi.
        let radius = self.nose_re * (0.5 * theta_rad).cos().powf(-2. * self.alpha);
        if radius.is_finite() && radius > 0. {
            Ok(radius)
        } else {
            Err(BoundaryError)
        }
    }
}

/// Jelinek et al. (2012), DOI 10.1029/2011JA017252, equations 14-16.
/// Axisymmetric pressure-only bow shock in aberrated GSE. Its recommended
/// pressure range is 0.6..=11 nPa, with dayside low-latitude support.
#[derive(Debug, Clone, Copy)]
pub struct Jelinek2012BowShock {
    nose_re: f64,
}
impl Jelinek2012BowShock {
    /// Mach number is a caller-supplied fast magnetosonic Mach number.
    /// M > 4 is a conservative library admission policy motivated by paper
    /// paragraph 25; it is not a fitted input to the pressure-only equation.
    pub fn new(pressure_npa: f64, fast_mach: f64) -> Result<Self, BoundaryError> {
        if !pressure_npa.is_finite()
            || !(0.6..=11.).contains(&pressure_npa)
            || !fast_mach.is_finite()
            || fast_mach <= 4.
        {
            return Err(BoundaryError);
        }
        Ok(Self {
            nose_re: 15.02 * pressure_npa.powf(-1. / 6.55),
        })
    }
    /// Nose distance in Earth radii, not a curvature radius.
    pub fn nose_re(self) -> f64 {
        self.nose_re
    }
    /// Cylindrical radius in Earth radii at dayside axial coordinate x in Re.
    /// Algebraically eliminates tau from the paper's parametric equations.
    /// No nightside extension or flank closure is supplied by this interface.
    pub fn cylindrical_radius_re(self, x_re: f64) -> Result<f64, BoundaryError> {
        if !x_re.is_finite() || !(0. ..=self.nose_re).contains(&x_re) {
            return Err(BoundaryError);
        }
        Ok(2. * (self.nose_re * (self.nose_re - x_re)).sqrt() / 1.17)
    }
}
