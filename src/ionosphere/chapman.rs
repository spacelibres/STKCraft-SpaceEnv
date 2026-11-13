use std::fmt;

/// Invalid input or a positive result outside the reliable floating-point range.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ChapmanError {
    InvalidInput,
    NumericalRange,
}
impl fmt::Display for ChapmanError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{}",
            match self {
                Self::InvalidInput => "invalid Chapman input",
                Self::NumericalRange => "Chapman result outside numerical range",
            }
        )
    }
}
impl std::error::Error for ChapmanError {}

/// Chapman-alpha layer with explicit peak density (m^-3), peak height and scale height (m).
#[derive(Debug, Clone, Copy)]
pub struct ChapmanAlpha {
    nm: f64,
    hm: f64,
    h: f64,
}
impl ChapmanAlpha {
    pub fn new(
        peak_density_m3: f64,
        peak_height_m: f64,
        scale_height_m: f64,
    ) -> Result<Self, ChapmanError> {
        if !peak_density_m3.is_finite()
            || peak_density_m3 <= 0.0
            || !peak_height_m.is_finite()
            || !scale_height_m.is_finite()
            || scale_height_m <= 0.0
        {
            return Err(ChapmanError::InvalidInput);
        }
        Ok(Self {
            nm: peak_density_m3,
            hm: peak_height_m,
            h: scale_height_m,
        })
    }
    fn z(&self, height: f64) -> Result<f64, ChapmanError> {
        if !height.is_finite() {
            return Err(ChapmanError::InvalidInput);
        }
        let z = (height - self.hm) / self.h;
        if !z.is_finite() {
            return Err(ChapmanError::NumericalRange);
        }
        Ok(z)
    }
    fn log_shape(z: f64) -> f64 {
        (-z - (-z).exp_m1()) * 0.5
    }
    fn positive(log: f64) -> Result<f64, ChapmanError> {
        let v = log.exp();
        if v.is_finite() && v > 0.0 {
            Ok(v)
        } else {
            Err(ChapmanError::NumericalRange)
        }
    }
    /// Electron density in m^-3 at the given height in metres.
    pub fn density(&self, height_m: f64) -> Result<f64, ChapmanError> {
        Self::positive(self.nm.ln() + Self::log_shape(self.z(height_m)?))
    }
    /// Finite vertical electron content in m^-2 between ordered heights in metres.
    pub fn vertical_tec(&self, lower_m: f64, upper_m: f64) -> Result<f64, ChapmanError> {
        if !lower_m.is_finite() || !upper_m.is_finite() || lower_m > upper_m {
            return Err(ChapmanError::InvalidInput);
        }
        if lower_m == upper_m {
            return Ok(0.0);
        }
        let z1 = self.z(lower_m)?;
        let z2 = self.z(upper_m)?;
        let width = upper_m - lower_m;
        if !width.is_finite() {
            return Err(ChapmanError::NumericalRange);
        }
        let t1 = (-z1 * 0.5).exp() / std::f64::consts::SQRT_2;
        let t2 = (-z2 * 0.5).exp() / std::f64::consts::SQRT_2;
        let (larger, smaller) = if t2 > 0.8 {
            (libm::erfc(t2), libm::erfc(t1))
        } else {
            (libm::erf(t1), libm::erf(t2))
        };
        let diff = larger - smaller;
        // Subnormal CDF values can lose precision before a large Nm or H
        // restores a normal final result. Use the local integral instead.
        if larger.is_normal()
            && (smaller == 0.0 || smaller.is_normal())
            && diff.is_normal()
            && diff > larger * 1e-4
        {
            return Self::positive(
                self.nm.ln()
                    + self.h.ln()
                    + (2.0 * std::f64::consts::PI * std::f64::consts::E).ln() * 0.5
                    + diff.ln(),
            );
        }
        // Eight-point Gauss-Legendre quadrature, for smooth local intervals only.
        if !z1.is_finite() || !z2.is_finite() || z2 - z1 > 0.05 {
            return Err(ChapmanError::NumericalRange);
        }
        let nodes = [
            0.1834346424956498,
            0.525532409916329,
            0.7966664774136267,
            0.9602898564975363,
        ];
        let weights = [
            0.362683783378362,
            0.3137066458778873,
            0.2223810344533745,
            0.1012285362903763,
        ];
        let span = width / self.h;
        if !span.is_finite() || span * (1.0 + (-z1).exp()) > 1.0 {
            return Err(ChapmanError::NumericalRange);
        }
        let mid = z1 + span * 0.5;
        let half = (width / self.h) * 0.5;
        let mut logs = [0.0_f64; 8];
        for i in 0..4 {
            logs[2 * i] = Self::log_shape(mid - half * nodes[i]);
            logs[2 * i + 1] = Self::log_shape(mid + half * nodes[i]);
        }
        let max = logs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if !max.is_finite() {
            return Err(ChapmanError::NumericalRange);
        }
        let mut sum = 0.0;
        for i in 0..4 {
            sum += weights[i] * ((logs[2 * i] - max).exp() + (logs[2 * i + 1] - max).exp());
        }
        Self::positive(self.nm.ln() + width.ln() + max + (sum * 0.5).ln())
    }
}
