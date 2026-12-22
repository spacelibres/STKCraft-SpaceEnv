//! T96 external magnetospheric field with explicit instantaneous inputs.
//!
//! Positions use GSM Earth radii (6371.2 km); output vectors use GSM nT.
//! This does not include IGRF or infer solar direction, time or activity.
//! The finite interface domain is not an observational accuracy guarantee.
mod kernel;

/// Caller-supplied instantaneous T96 drivers; no hidden defaults or history.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct T96Input {
    pub dynamic_pressure_npa: f64,
    pub dst_nt: f64,
    pub imf_by_gsm_nt: f64,
    pub imf_bz_gsm_nt: f64,
    /// Geodipole tilt angle, radians, in [-pi/2, pi/2].
    pub dipole_tilt_rad: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum T96Error {
    NonFiniteInput,
    OutsideDomain(&'static str),
    /// Singular or non-representable result; never substituted with zero.
    NumericalFailure,
}

impl std::fmt::Display for T96Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NonFiniteInput => f.write_str("T96 inputs must be finite"),
            Self::OutsideDomain(name) => write!(f, "T96 input outside supported domain: {name}"),
            Self::NumericalFailure => f.write_str("T96 field is singular or not finite"),
        }
    }
}
impl std::error::Error for T96Error {}

/// Immutable, reentrant native T96 evaluator. Every call owns its work state.
#[derive(Debug, Clone, Copy)]
pub struct T96 {
    input: T96Input,
}

impl T96 {
    /// Positive finite pressure, Dst [-100,20] nT, IMF By/Bz [-10,10] nT.
    /// These explicit conservative interface bounds are not a universal
    /// physical validity envelope or a claim of accurate storm extrapolation.
    pub fn new(input: T96Input) -> Result<Self, T96Error> {
        let values = [
            input.dynamic_pressure_npa,
            input.dst_nt,
            input.imf_by_gsm_nt,
            input.imf_bz_gsm_nt,
            input.dipole_tilt_rad,
        ];
        if values.iter().any(|x| !x.is_finite()) {
            return Err(T96Error::NonFiniteInput);
        }
        if input.dynamic_pressure_npa <= 0. {
            return Err(T96Error::OutsideDomain("pressure > 0 nPa"));
        }
        if !(-100. ..=20.).contains(&input.dst_nt) {
            return Err(T96Error::OutsideDomain("Dst [-100,20] nT"));
        }
        if input.imf_by_gsm_nt.abs() > 10. || input.imf_bz_gsm_nt.abs() > 10. {
            return Err(T96Error::OutsideDomain("IMF By/Bz [-10,10] nT"));
        }
        if input.dipole_tilt_rad.abs() > std::f64::consts::FRAC_PI_2 {
            return Err(T96Error::OutsideDomain("tilt [-pi/2,pi/2] rad"));
        }
        Ok(Self { input })
    }

    pub fn input(&self) -> T96Input {
        self.input
    }

    /// External-only GSM vector in nT at a GSM position in Re=6371.2 km.
    /// Radius must satisfy 1 < r < 60 Re; no input clamping is performed.
    ///
    /// Preserve the model's magnetopause-layer interpolation and exterior
    /// reference-dipole subtraction. Adding a modern internal field outside
    /// the model boundary does not exactly cancel that historical dipole.
    pub fn field_gsm_nt(&self, position_gsm_re: [f64; 3]) -> Result<[f64; 3], T96Error> {
        if position_gsm_re.iter().any(|x| !x.is_finite()) {
            return Err(T96Error::NonFiniteInput);
        }
        let radius = position_gsm_re[0]
            .hypot(position_gsm_re[1])
            .hypot(position_gsm_re[2]);
        if !(1. < radius && radius < 60.) {
            return Err(T96Error::OutsideDomain("radius (1,60) Re"));
        }
        let i = self.input;
        let result = kernel::evaluate(
            [
                i.dynamic_pressure_npa,
                i.dst_nt,
                i.imf_by_gsm_nt,
                i.imf_bz_gsm_nt,
            ],
            i.dipole_tilt_rad,
            position_gsm_re,
        );
        if result.iter().any(|x| !x.is_finite()) {
            return Err(T96Error::NumericalFailure);
        }
        Ok(result)
    }
}
