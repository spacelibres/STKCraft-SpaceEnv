use super::solar_irradiance;
use std::f64::consts::PI;
/// Explicit adaptive integration limits for reflected irradiance.
#[derive(Debug, Clone, Copy)]
pub struct QuadratureOptions {
    /// Target absolute error in W/m², strictly positive and finite.
    pub absolute_tolerance_w_m2: f64,
    /// Maximum integrand evaluations, at least five.
    pub max_evaluations: usize,
}
/// Irradiance on a unit receiving plane whose normal points to the sphere center.
#[derive(Debug, Clone, Copy)]
pub struct PlanetaryIrradiance {
    pub irradiance_w_m2: f64,
    /// Sum of local Simpson error estimates; not a rigorous global error bound.
    pub estimated_error_w_m2: f64,
    pub evaluations: usize,
}
/// Invalid configuration, numerical range failure or exhausted integration budget.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PlanetaryError {
    InvalidInput,
    Unrepresentable,
    NonConvergence,
}
impl std::fmt::Display for PlanetaryError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::InvalidInput => "invalid Lambertian sphere input",
            Self::Unrepresentable => "Lambertian sphere result is not representable",
            Self::NonConvergence => "Lambertian sphere integration did not converge",
        })
    }
}
impl std::error::Error for PlanetaryError {}
/// Irradiance on a plane facing the sphere center, from uniform surface exitance (W/m²).
pub fn uniform_sphere_ir(
    radius_m: f64,
    distance_m: f64,
    exitance_w_m2: f64,
) -> Result<f64, PlanetaryError> {
    if !radius_m.is_finite()
        || !distance_m.is_finite()
        || radius_m <= 0.
        || distance_m <= radius_m
        || !exitance_w_m2.is_finite()
        || exitance_w_m2 < 0.0
    {
        return Err(PlanetaryError::InvalidInput);
    }
    solar_irradiance(radius_m, exitance_w_m2, distance_m, 1.)
        .map_err(|_| PlanetaryError::Unrepresentable)
}
/// Center-facing plane irradiance from a uniform Lambertian sphere illuminated by parallel rays.
/// Phase is the angle at the sphere center between the directions to Sun and
/// observer, in [0, π]. Surface reflectance is A; outgoing reflected radiance
/// is A S max(0,cos(incidence))/π. No solar constant or planet temperature is set.
pub fn uniform_sphere_albedo(
    radius_m: f64,
    distance_m: f64,
    incident_solar: f64,
    reflectance: f64,
    phase: f64,
    options: QuadratureOptions,
) -> Result<PlanetaryIrradiance, PlanetaryError> {
    if !radius_m.is_finite()
        || !distance_m.is_finite()
        || radius_m <= 0.
        || distance_m <= radius_m
        || !incident_solar.is_finite()
        || incident_solar < 0.
        || !reflectance.is_finite()
        || !(0. ..=1.).contains(&reflectance)
        || !phase.is_finite()
        || !(0. ..=PI).contains(&phase)
        || !options.absolute_tolerance_w_m2.is_finite()
        || options.absolute_tolerance_w_m2 <= 0.
        || options.max_evaluations < 5
    {
        return Err(PlanetaryError::InvalidInput);
    }
    let zero = PlanetaryIrradiance {
        irradiance_w_m2: 0.,
        estimated_error_w_m2: 0.,
        evaluations: 0,
    };
    if incident_solar == 0. || reflectance == 0. || phase == PI {
        return Ok(zero);
    }
    let q = radius_m / distance_m;
    let (s, c) = phase.sin_cos();
    if c < 0. && s <= q {
        return Ok(zero);
    }
    let umax = if c < 0. {
        (s - q) / (s - q).hypot(c)
    } else {
        1.
    };
    let scale = solar_irradiance(radius_m, incident_solar, distance_m, reflectance)
        .map_err(|_| PlanetaryError::Unrepresentable)?;
    let f = |t: f64| {
        let u = t * umax;
        let h = ((1. - q) * (1. + q) + q * q * u * u).sqrt();
        let z = q * (1. - u * u) + u * h;
        let w = (1. - u * u).max(0.).sqrt() * ((1. - q) * (1. + q) / (h + q * u));
        let a = w * s;
        let b = z * c;
        let j = if b >= a {
            2. * PI * b
        } else if b <= -a {
            0.
        } else {
            let g = (-b / a).clamp(-1., 1.).acos();
            let v = if g < 0.01 {
                let g2 = g * g;
                g * g2 * (1. / 3. - g2 / 30. + g2 * g2 / 840.)
            } else {
                g.sin() - g * g.cos()
            };
            2. * a * v
        };
        u * j * umax / PI
    };
    let mut n = 0usize;
    let fa = f(0.);
    let fm = f(0.5);
    let fb = f(1.);
    n += 3;
    let initial = (fa + 4. * fm + fb) / 6.;
    let mut stack = vec![(
        0.,
        1.,
        fa,
        fm,
        fb,
        initial,
        options.absolute_tolerance_w_m2 / scale,
    )];
    let mut sum = 0.;
    let mut err = 0.;
    while let Some((a, b, fa, fm, fb, whole, tol)) = stack.pop() {
        if n + 2 > options.max_evaluations {
            return Err(PlanetaryError::NonConvergence);
        }
        let m = (a + b) / 2.;
        let fl = f((a + m) / 2.);
        let fr = f((m + b) / 2.);
        n += 2;
        let left = (m - a) * (fa + 4. * fl + fm) / 6.;
        let right = (b - m) * (fm + 4. * fr + fb) / 6.;
        let delta = left + right - whole;
        if delta.abs() / 15. <= tol {
            sum += left + right + delta / 15.;
            err += delta.abs() / 15.;
        } else {
            if m == a || m == b {
                return Err(PlanetaryError::NonConvergence);
            }
            stack.push((m, b, fm, fr, fb, right, tol / 2.));
            stack.push((a, m, fa, fl, fm, left, tol / 2.));
        }
    }
    let value = scale * sum;
    if value <= 0.
        || !value.is_finite()
        || !err.is_finite()
        || err < 0.
        || !(scale * err).is_finite()
    {
        return Err(PlanetaryError::Unrepresentable);
    }
    Ok(PlanetaryIrradiance {
        irradiance_w_m2: value,
        estimated_error_w_m2: scale * err,
        evaluations: n,
    })
}
