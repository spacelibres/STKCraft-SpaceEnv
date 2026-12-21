use std::fmt;

use stkcraft_time::UtcDateTime;

use super::field::{synthesize, Field, Geodetic, MagneticError};
use super::REFERENCE_RADIUS_KM;

/// Coefficient-file layout.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ModelFormat {
    /// Multi-epoch IGRF `COF` file; the last block may carry secular variation.
    IgfrCof,
    /// Single-epoch WMM `COF` file with secular variation on every line.
    WmmCof,
}

/// A parsed main-field model.
///
/// The model keeps only what the file states: epoch, degree, coefficients,
/// validity interval and, when present, the altitude range from the IGRF header.
#[derive(Debug, Clone)]
pub struct MagneticModel {
    name: String,
    format: ModelFormat,
    reference_radius_km: f64,
    validity: (f64, f64),
    height_range_km: Option<(f64, f64)>,
    epochs: Vec<Epoch>,
}

#[derive(Debug, Clone)]
struct Epoch {
    epoch_year: f64,
    max_degree: usize,
    g: Vec<f64>,
    h: Vec<f64>,
    g_dot: Vec<f64>,
    h_dot: Vec<f64>,
}

impl Epoch {
    fn new(epoch_year: f64, max_degree: usize) -> Self {
        let stride = max_degree + 1;
        let size = stride * stride;
        Self {
            epoch_year,
            max_degree,
            g: vec![0.0; size],
            h: vec![0.0; size],
            g_dot: vec![0.0; size],
            h_dot: vec![0.0; size],
        }
    }

    fn stride(&self) -> usize {
        self.max_degree + 1
    }

    fn set_secular_variation(&mut self, n: usize, m: usize, g_dot: f64, h_dot: f64) {
        let index = n * self.stride() + m;
        self.g_dot[index] = g_dot;
        self.h_dot[index] = h_dot;
    }

    fn coefficient(&self, n: usize, m: usize) -> (f64, f64) {
        if n > self.max_degree {
            return (0.0, 0.0);
        }
        let index = n * self.stride() + m;
        (self.g[index], self.h[index])
    }

    fn to_coefficients(&self) -> CoefficientsAtTime {
        CoefficientsAtTime {
            max_degree: self.max_degree,
            g: self.g.clone(),
            h: self.h.clone(),
        }
    }

    fn offset(&self, delta_years: f64) -> CoefficientsAtTime {
        let stride = self.stride();
        let mut g = self.g.clone();
        let mut h = self.h.clone();
        for n in 1..=self.max_degree {
            for m in 0..=n {
                let index = n * stride + m;
                g[index] += delta_years * self.g_dot[index];
                h[index] += delta_years * self.h_dot[index];
            }
        }
        CoefficientsAtTime {
            max_degree: self.max_degree,
            g,
            h,
        }
    }

    fn blended(&self, next: &Epoch, fraction: f64) -> CoefficientsAtTime {
        let max_degree = self.max_degree.max(next.max_degree);
        let stride = max_degree + 1;
        let mut g = vec![0.0; stride * stride];
        let mut h = vec![0.0; stride * stride];
        for n in 1..=max_degree {
            for m in 0..=n {
                let (g0, h0) = self.coefficient(n, m);
                let (g1, h1) = next.coefficient(n, m);
                let index = n * stride + m;
                g[index] = g0 + fraction * (g1 - g0);
                h[index] = h0 + fraction * (h1 - h0);
            }
        }
        CoefficientsAtTime { max_degree, g, h }
    }
}

/// Coefficients valid at one instant.
#[derive(Debug, Clone)]
pub(crate) struct CoefficientsAtTime {
    pub(crate) max_degree: usize,
    pub(crate) g: Vec<f64>,
    pub(crate) h: Vec<f64>,
}

/// Failure while reading a coefficient file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParseError {
    pub line: usize,
    pub message: String,
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "line {}: {}", self.line, self.message)
    }
}

impl std::error::Error for ParseError {}

impl ParseError {
    fn new(line: usize, message: impl Into<String>) -> Self {
        Self {
            line,
            message: message.into(),
        }
    }
}

impl MagneticModel {
    /// Parse either an IGRF or a WMM `COF` text.
    pub fn parse(text: &str) -> Result<Self, ParseError> {
        let first = text
            .lines()
            .enumerate()
            .map(|(number, line)| (number + 1, line.trim()))
            .find(|(_, line)| !line.is_empty() && !line.starts_with('#'))
            .ok_or_else(|| ParseError::new(1, "file is empty"))?;
        let looks_numeric = first
            .1
            .split_whitespace()
            .next()
            .map(|token| token.parse::<f64>().is_ok())
            .unwrap_or(false);
        if looks_numeric {
            Self::parse_wmm(text)
        } else {
            Self::parse_igrf(text)
        }
    }

    fn parse_igrf(text: &str) -> Result<Self, ParseError> {
        let mut epochs: Vec<Epoch> = Vec::new();
        let mut name = String::new();
        let mut validity_start = f64::NAN;
        let mut validity_end = f64::NAN;
        let mut height_range = None;

        for (number, raw) in text.lines().enumerate() {
            let line = number + 1;
            let fields: Vec<&str> = raw.split_whitespace().collect();
            if fields.is_empty() || fields[0].starts_with('#') {
                continue;
            }
            let is_header = fields[0].parse::<i32>().is_err();
            if is_header {
                if fields.len() < 9 {
                    return Err(ParseError::new(line, "IGRF header has too few fields"));
                }
                let epoch = parse_number(fields[1], line)?;
                let max_degree = parse_usize(fields[2], line)?;
                let min_year = parse_number(fields[5], line)?;
                let max_year = parse_number(fields[6], line)?;
                let min_alt = parse_number(fields[7], line)?;
                let max_alt = parse_number(fields[8], line)?;
                if name.is_empty() {
                    name = fields[0].to_string();
                }
                if validity_start.is_nan() {
                    validity_start = min_year;
                }
                validity_end = max_year;
                height_range = Some((min_alt, max_alt));
                if epochs.last().map(|e| e.epoch_year) == Some(epoch) {
                    return Err(ParseError::new(line, "duplicate epoch block"));
                }
                epochs.push(Epoch::new(epoch, max_degree));
                continue;
            }

            if fields.len() < 6 {
                return Err(ParseError::new(line, "IGRF coefficient line is incomplete"));
            }
            let n = parse_usize(fields[0], line)?;
            let m = parse_usize(fields[1], line)?;
            let g = parse_number(fields[2], line)?;
            let h = parse_number(fields[3], line)?;
            let g_dot = parse_number(fields[4], line)?;
            let h_dot = parse_number(fields[5], line)?;
            let epoch = epochs
                .last_mut()
                .ok_or_else(|| ParseError::new(line, "coefficient before any header"))?;
            if n > epoch.max_degree || m > n {
                return Err(ParseError::new(
                    line,
                    format!(
                        "degree/order {n}/{m} exceeds header degree {}",
                        epoch.max_degree
                    ),
                ));
            }
            let index = n * epoch.stride() + m;
            epoch.g[index] = g;
            epoch.h[index] = h;
            epoch.set_secular_variation(n, m, g_dot, h_dot);
        }

        if epochs.is_empty() {
            return Err(ParseError::new(1, "no IGRF epoch blocks found"));
        }
        for epoch in &epochs {
            if epoch.epoch_year.is_nan() {
                return Err(ParseError::new(1, "epoch is not a number"));
            }
        }
        Ok(Self {
            name,
            format: ModelFormat::IgfrCof,
            reference_radius_km: REFERENCE_RADIUS_KM,
            validity: (validity_start, validity_end),
            height_range_km: height_range,
            epochs,
        })
    }

    fn parse_wmm(text: &str) -> Result<Self, ParseError> {
        let mut rows: Vec<(usize, usize, f64, f64, f64, f64)> = Vec::new();
        let mut header: Option<(f64, String)> = None;
        for (number, raw) in text.lines().enumerate() {
            let line = number + 1;
            let fields: Vec<&str> = raw.split_whitespace().collect();
            if fields.is_empty() {
                continue;
            }
            if header.is_none() {
                if fields.len() < 2 {
                    return Err(ParseError::new(line, "WMM header has too few fields"));
                }
                header = Some((parse_number(fields[0], line)?, fields[1].to_string()));
                continue;
            }
            if fields[0].starts_with("9999") {
                break;
            }
            if fields.len() < 6 {
                return Err(ParseError::new(line, "WMM coefficient line is incomplete"));
            }
            let n = parse_usize(fields[0], line)?;
            let m = parse_usize(fields[1], line)?;
            if m > n {
                return Err(ParseError::new(line, "order exceeds degree"));
            }
            rows.push((
                n,
                m,
                parse_number(fields[2], line)?,
                parse_number(fields[3], line)?,
                parse_number(fields[4], line)?,
                parse_number(fields[5], line)?,
            ));
        }

        let (epoch_year, name) = header.ok_or_else(|| ParseError::new(1, "missing WMM header"))?;
        let max_degree = rows.iter().map(|row| row.0).max().unwrap_or(0);
        if max_degree == 0 {
            return Err(ParseError::new(1, "no WMM coefficients found"));
        }
        let mut epoch = Epoch::new(epoch_year, max_degree);
        for (n, m, g, h, g_dot, h_dot) in rows {
            if n > max_degree {
                return Err(ParseError::new(1, "degree exceeds maximum"));
            }
            let index = n * epoch.stride() + m;
            epoch.g[index] = g;
            epoch.h[index] = h;
            epoch.set_secular_variation(n, m, g_dot, h_dot);
        }
        Ok(Self {
            name,
            format: ModelFormat::WmmCof,
            reference_radius_km: REFERENCE_RADIUS_KM,
            validity: (epoch_year, epoch_year + 5.0),
            height_range_km: None,
            epochs: vec![epoch],
        })
    }

    pub fn name(&self) -> &str {
        &self.name
    }

    pub fn format(&self) -> ModelFormat {
        self.format
    }

    /// Inclusive validity interval in decimal years, taken from the file.
    pub fn validity(&self) -> (f64, f64) {
        self.validity
    }

    /// Altitude range stated by the coefficient file, when it states one.
    pub fn height_range_km(&self) -> Option<(f64, f64)> {
        self.height_range_km
    }

    pub fn reference_radius_km(&self) -> f64 {
        self.reference_radius_km
    }

    /// Evaluate the internal field at a decimal year and geodetic position.
    pub fn evaluate(&self, time_year: f64, position: Geodetic) -> Result<Field, MagneticError> {
        if !time_year.is_finite() {
            return Err(MagneticError::NonFiniteInput);
        }
        let (min_year, max_year) = self.validity;
        if time_year < min_year || time_year > max_year {
            return Err(MagneticError::TimeOutsideValidity {
                time_year,
                min_year,
                max_year,
            });
        }
        if let Some((min_km, max_km)) = self.height_range_km {
            if position.height_km < min_km || position.height_km > max_km {
                return Err(MagneticError::HeightOutsideRange {
                    height_km: position.height_km,
                    min_km,
                    max_km,
                });
            }
        }
        synthesize(position, &self.coefficients_at(time_year))
    }

    /// Full internal spherical-harmonic field in Earth-fixed Cartesian axes.
    ///
    /// Position is in metres; the returned vector is in tesla. This explicit
    /// exterior continuation is restricted to radius >= WGS84 equatorial radius.
    /// It does not apply the geodetic COF height envelope used by `evaluate`.
    /// This is an internal-source field, not a complete magnetosphere model;
    /// no external currents, solar-wind response or accuracy at high altitude
    /// are implied. Coefficient time validity remains enforced.
    pub fn internal_field_ecef(
        &self,
        year: f64,
        position_m: [f64; 3],
    ) -> Result<[f64; 3], MagneticError> {
        if !year.is_finite() || position_m.iter().any(|v| !v.is_finite()) {
            return Err(MagneticError::NonFiniteInput);
        }
        let (min_year, max_year) = self.validity;
        if year < min_year || year > max_year {
            return Err(MagneticError::TimeOutsideValidity {
                time_year: year,
                min_year,
                max_year,
            });
        }
        let [x, y, z] = position_m.map(|v| v / 1000.0);
        let rho = x.hypot(y);
        let r = rho.hypot(z);
        if !r.is_finite() {
            return Err(MagneticError::NonFiniteInput);
        }
        if r < super::WGS84_A_KM {
            return Err(MagneticError::HeightOutsideRange {
                height_km: r - super::WGS84_A_KM,
                min_km: 0.0,
                max_km: f64::INFINITY,
            });
        }
        let lon = y.atan2(x);
        let (sl, cl) = lon.sin_cos();
        let s = z / r;
        let c = rho / r;
        let f = super::field::spherical_field(r, s, c, lon, 1.0, 0.0, &self.coefficients_at(year))?;
        Ok([
            -s * cl * f.north_t - sl * f.east_t - c * cl * f.down_t,
            -s * sl * f.north_t + cl * f.east_t - c * sl * f.down_t,
            c * f.north_t - s * f.down_t,
        ])
    }

    /// Evaluate the field at a civil UTC date.
    ///
    /// IGRF and WMM use decimal years in UTC and ignore leap seconds. The
    /// calendar conversion is delegated to `stkcraft-time`.
    pub fn evaluate_at_utc(
        &self,
        utc: UtcDateTime,
        position: Geodetic,
    ) -> Result<Field, MagneticError> {
        let year =
            crate::time::decimal_year_utc(&utc).map_err(|_| MagneticError::InvalidUtcDate)?;
        self.evaluate(year, position)
    }

    fn coefficients_at(&self, time_year: f64) -> CoefficientsAtTime {
        let last = self.epochs.last().expect("model has at least one epoch");
        if self.epochs.len() == 1 {
            return last.offset(time_year - last.epoch_year);
        }
        if time_year > last.epoch_year {
            return last.offset(time_year - last.epoch_year);
        }
        let mut index = 0;
        while index + 1 < self.epochs.len() && self.epochs[index + 1].epoch_year <= time_year {
            index += 1;
        }
        if index + 1 == self.epochs.len() {
            return self.epochs[index].to_coefficients();
        }
        let current = &self.epochs[index];
        let next = &self.epochs[index + 1];
        let fraction = (time_year - current.epoch_year) / (next.epoch_year - current.epoch_year);
        current.blended(next, fraction)
    }
}

fn parse_number(token: &str, line: usize) -> Result<f64, ParseError> {
    token
        .parse::<f64>()
        .map_err(|_| ParseError::new(line, format!("invalid number '{token}'")))
}

fn parse_usize(token: &str, line: usize) -> Result<usize, ParseError> {
    token
        .parse::<usize>()
        .map_err(|_| ParseError::new(line, format!("invalid integer '{token}'")))
}
impl MagneticModel {
    /// Construct the degree-one centered dipole at a decimal year.
    pub fn centered_dipole(&self, year: f64) -> Result<super::CenteredDipole, super::DipoleError> {
        if !year.is_finite() {
            return Err(super::DipoleError::Magnetic(MagneticError::NonFiniteInput));
        }
        let (min_year, max_year) = self.validity;
        if year < min_year || year > max_year {
            return Err(super::DipoleError::Magnetic(
                MagneticError::TimeOutsideValidity {
                    time_year: year,
                    min_year,
                    max_year,
                },
            ));
        }
        let c = self.coefficients_at(year);
        let stride = c.max_degree + 1;
        if c.max_degree < 1 {
            return Err(super::DipoleError::InvalidParameters);
        }
        super::CenteredDipole::from_gauss(
            self.reference_radius_km * 1000.0,
            c.g[stride] * 1e-9,
            c.g[stride + 1] * 1e-9,
            c.h[stride + 1] * 1e-9,
        )
    }
}
