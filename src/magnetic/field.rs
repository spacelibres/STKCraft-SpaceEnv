use core::f64::consts::PI;
use std::fmt;

use super::cof::CoefficientsAtTime;
use super::{REFERENCE_RADIUS_KM, WGS84_A_KM, WGS84_INV_F};

/// Position on the WGS84 ellipsoid, in degrees and kilometres.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Geodetic {
    pub latitude_deg: f64,
    pub longitude_deg: f64,
    pub height_km: f64,
}

impl Geodetic {
    pub fn new(latitude_deg: f64, longitude_deg: f64, height_km: f64) -> Self {
        Self {
            latitude_deg,
            longitude_deg,
            height_km,
        }
    }

    fn validate(self) -> Result<(f64, f64), MagneticError> {
        if !self.latitude_deg.is_finite()
            || !self.longitude_deg.is_finite()
            || !self.height_km.is_finite()
        {
            return Err(MagneticError::NonFiniteInput);
        }
        if self.latitude_deg.abs() > 90.0 {
            return Err(MagneticError::LatitudeOutOfRange {
                latitude_deg: self.latitude_deg,
            });
        }
        let longitude_deg = ((self.longitude_deg + 180.0).rem_euclid(360.0)) - 180.0;
        Ok((self.latitude_deg * PI / 180.0, longitude_deg * PI / 180.0))
    }
}

/// Geodetic north, east and down field components, in tesla.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Field {
    pub north_t: f64,
    pub east_t: f64,
    pub down_t: f64,
}

impl Field {
    /// Horizontal intensity, tesla.
    pub fn horizontal_t(self) -> f64 {
        self.north_t.hypot(self.east_t)
    }

    /// Total intensity, tesla.
    pub fn total_t(self) -> f64 {
        self.horizontal_t().hypot(self.down_t)
    }

    /// Declination, radians east of geodetic north.
    pub fn declination_rad(self) -> f64 {
        self.east_t.atan2(self.north_t)
    }

    /// Inclination, radians positive downwards.
    pub fn inclination_rad(self) -> f64 {
        self.down_t.atan2(self.horizontal_t())
    }
}

/// Reasons a field cannot be evaluated.
#[derive(Debug, Clone, PartialEq)]
pub enum MagneticError {
    NonFiniteInput,
    InvalidUtcDate,
    LatitudeOutOfRange {
        latitude_deg: f64,
    },
    TimeOutsideValidity {
        time_year: f64,
        min_year: f64,
        max_year: f64,
    },
    HeightOutsideRange {
        height_km: f64,
        min_km: f64,
        max_km: f64,
    },
}

impl fmt::Display for MagneticError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonFiniteInput => write!(f, "input contains a non-finite value"),
            Self::InvalidUtcDate => write!(f, "UTC date cannot be converted to a decimal year"),
            Self::LatitudeOutOfRange { latitude_deg } => {
                write!(f, "latitude {latitude_deg} deg is outside [-90, 90]")
            }
            Self::TimeOutsideValidity {
                time_year,
                min_year,
                max_year,
            } => write!(
                f,
                "time {time_year} is outside model validity [{min_year}, {max_year}]"
            ),
            Self::HeightOutsideRange {
                height_km,
                min_km,
                max_km,
            } => write!(
                f,
                "height {height_km} km is outside model range [{min_km}, {max_km}] km"
            ),
        }
    }
}

impl std::error::Error for MagneticError {}

/// Evaluate the internal field at a geodetic position.
///
/// The coefficients are Schmidt semi-normalised and the output frame is
/// geodetic NED. Intermediate values are in nanotesla and converted to tesla
/// only at the end.
pub(crate) fn synthesize(
    geo: Geodetic,
    coefficients: &CoefficientsAtTime,
) -> Result<Field, MagneticError> {
    let (lat_rad, lon_rad) = geo.validate()?;

    let (radius_km, cos_colat, sin_colat, cos_delta, sin_delta) =
        geodetic_to_geocentric(lat_rad, geo.height_km);

    spherical_field(
        radius_km,
        cos_colat,
        sin_colat,
        lon_rad,
        cos_delta,
        sin_delta,
        coefficients,
    )
}

pub(crate) fn spherical_field(
    radius_km: f64,
    cos_colat: f64,
    sin_colat: f64,
    lon_rad: f64,
    cos_delta: f64,
    sin_delta: f64,
    coefficients: &CoefficientsAtTime,
) -> Result<Field, MagneticError> {
    let max_degree = coefficients.max_degree;
    let size = max_degree * (max_degree + 3) / 2 + 1;
    let mut p = vec![0.0; size];
    let mut dp = vec![0.0; size];
    let mut m_over_sin = vec![0.0; size];

    p[0] = 1.0;
    if max_degree >= 1 {
        p[1] = cos_colat;
        p[2] = sin_colat;
        dp[1] = -sin_colat;
        dp[2] = cos_colat;
        m_over_sin[2] = 1.0;
    }

    let epsilon = 1.0e-6;
    for n in 2..=max_degree {
        let diagonal = n * (n + 1) / 2 + n;
        let previous_diagonal = (n - 1) * n / 2 + (n - 1);
        let factor = (1.0 - 1.0 / (2.0 * n as f64)).sqrt();
        p[diagonal] = factor * sin_colat * p[previous_diagonal];
        dp[diagonal] =
            factor * (sin_colat * dp[previous_diagonal] + cos_colat * p[previous_diagonal]);
        m_over_sin[diagonal] = if sin_colat.abs() > epsilon {
            n as f64 * p[diagonal] / sin_colat
        } else {
            dp[diagonal] * cos_colat
        };

        for m in 0..n {
            let index = n * (n + 1) / 2 + m;
            let previous = (n - 1) * n / 2 + m;
            let two_back = (n - 2) * (n - 1) / 2 + m;
            let a = (2 * n - 1) as f64;
            let b = (((n - 1 + m) * (n - 1 - m)) as f64).sqrt();
            let c = (((n + m) * (n - m)) as f64).sqrt();
            p[index] = (a * cos_colat * p[previous] - b * p[two_back]) / c;
            dp[index] =
                (a * (cos_colat * dp[previous] - sin_colat * p[previous]) - b * dp[two_back]) / c;
            m_over_sin[index] = if sin_colat.abs() > epsilon {
                m as f64 * p[index] / sin_colat
            } else if m == 1 {
                dp[index] * cos_colat
            } else {
                0.0
            };
        }
    }

    let mut cos_m = vec![0.0; max_degree + 1];
    let mut sin_m = vec![0.0; max_degree + 1];
    for m in 0..=max_degree {
        let (sin_value, cos_value) = ((m as f64) * lon_rad).sin_cos();
        cos_m[m] = cos_value;
        sin_m[m] = sin_value;
    }

    let stride = max_degree + 1;
    let mut north = 0.0;
    let mut east = 0.0;
    let mut down = 0.0;
    let ratio = REFERENCE_RADIUS_KM / radius_km;

    for n in 1..=max_degree {
        let radial = ratio.powi((n + 2) as i32);
        for m in 0..=n {
            let index = n * (n + 1) / 2 + m;
            let coefficient_index = n * stride + m;
            let g = coefficients.g[coefficient_index];
            let h = coefficients.h[coefficient_index];
            let longitudinal = g * cos_m[m] + h * sin_m[m];
            north += radial * longitudinal * dp[index];
            down -= radial * (n + 1) as f64 * longitudinal * p[index];
            if m > 0 {
                let azimuthal = g * sin_m[m] - h * cos_m[m];
                east += radial * azimuthal * m_over_sin[index];
            }
        }
    }

    let north_t = (north * cos_delta + down * sin_delta) * 1.0e-9;
    let down_t = (down * cos_delta - north * sin_delta) * 1.0e-9;
    let east_t = east * 1.0e-9;

    Ok(Field {
        north_t,
        east_t,
        down_t,
    })
}

/// Convert geodetic height and latitude to geocentric radius and colatitude.
///
/// Returns `(radius_km, cos(colatitude), sin(colatitude), cos(delta), sin(delta))`
/// where `delta` is the angle between geodetic and geocentric latitude.
fn geodetic_to_geocentric(lat_rad: f64, height_km: f64) -> (f64, f64, f64, f64, f64) {
    let a = WGS84_A_KM;
    let b = a * (1.0 - 1.0 / WGS84_INV_F);
    let a2 = a * a;
    let b2 = b * b;
    let c2 = a2 - b2;
    let a4 = a2 * a2;
    let b4 = b2 * b2;
    let c4 = a4 - b4;

    let (sin_lat, cos_lat) = lat_rad.sin_cos();
    let sin_lat2 = sin_lat * sin_lat;
    let cos_lat2 = cos_lat * cos_lat;

    let rho = (a2 - c2 * sin_lat2).sqrt();
    let height_rho = height_km * rho;
    let ratio = (height_rho + a2) / (height_rho + b2);
    let cos_colat = sin_lat / (ratio * ratio * cos_lat2 + sin_lat2).sqrt();
    let sin_colat = (1.0 - cos_colat * cos_colat).max(0.0).sqrt();
    let radius =
        (height_km * height_km + 2.0 * height_rho + (a4 - c4 * sin_lat2) / (rho * rho)).sqrt();
    let delta_base = (a2 * cos_lat2 + b2 * sin_lat2).sqrt();
    let cos_delta = (height_km + delta_base) / radius;
    let sin_delta = c2 * cos_lat * sin_lat / (radius * delta_base);

    (radius, cos_colat, sin_colat, cos_delta, sin_delta)
}
