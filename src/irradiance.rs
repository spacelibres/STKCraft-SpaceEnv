//! Solar irradiance from explicit reference values.
/// Invalid input or unrepresentable result.
#[derive(Debug, Clone, Copy)]
pub struct InvalidIrradiance;
impl std::fmt::Display for InvalidIrradiance {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("invalid irradiance input or result")
    }
}
impl std::error::Error for InvalidIrradiance {}
/// Irradiance normal to incoming rays, W/m², attenuated by visible fraction.
/// Both distances must be positive finite metres, and reference irradiance nonnegative.
pub fn solar_irradiance(
    reference_distance_m: f64,
    reference_w_m2: f64,
    distance_m: f64,
    visible_fraction: f64,
) -> Result<f64, InvalidIrradiance> {
    if !reference_distance_m.is_finite()
        || reference_distance_m <= 0.0
        || !distance_m.is_finite()
        || distance_m <= 0.0
        || !reference_w_m2.is_finite()
        || reference_w_m2 < 0.0
        || !visible_fraction.is_finite()
        || !(0.0..=1.0).contains(&visible_fraction)
    {
        return Err(InvalidIrradiance);
    }
    if reference_w_m2 == 0.0 || visible_fraction == 0.0 {
        return Ok(0.0);
    }
    let ratio = reference_distance_m / distance_m;
    let square = ratio * ratio;
    let intermediate = reference_w_m2 * square;
    let direct = intermediate * visible_fraction;
    if ratio.is_normal() && square.is_normal() && intermediate.is_normal() && direct.is_normal() {
        return Ok(direct);
    }
    // Logarithms avoid spurious intermediate overflow and underflow.
    let log_value = reference_w_m2.ln()
        + 2.0 * (reference_distance_m.ln() - distance_m.ln())
        + visible_fraction.ln();
    let value = log_value.exp();
    if !value.is_finite() || value == 0.0 {
        Err(InvalidIrradiance)
    } else {
        Ok(value)
    }
}
/// Project onto a plane. Direction points from receiver toward Sun; normal points outward.
/// Both vectors must have unit norm within 1e-12.
pub fn projected_irradiance(
    normal_irradiance_w_m2: f64,
    direction_to_sun: [f64; 3],
    normal: [f64; 3],
) -> Result<f64, InvalidIrradiance> {
    if !normal_irradiance_w_m2.is_finite() || normal_irradiance_w_m2 < 0.0 {
        return Err(InvalidIrradiance);
    }
    for v in [direction_to_sun, normal] {
        if v.iter().any(|x| !x.is_finite()) || (v[0].hypot(v[1]).hypot(v[2]) - 1.0).abs() > 1e-12 {
            return Err(InvalidIrradiance);
        }
    }
    let dot = (0..3)
        .map(|i| direction_to_sun[i] * normal[i])
        .sum::<f64>()
        .clamp(0.0, 1.0);
    let value = normal_irradiance_w_m2 * dot;
    if normal_irradiance_w_m2 > 0.0 && dot > 0.0 && value == 0.0 {
        Err(InvalidIrradiance)
    } else {
        Ok(value)
    }
}

mod planetary;
pub use planetary::*;
