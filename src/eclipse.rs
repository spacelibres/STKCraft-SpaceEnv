//! Single spherical occultor and uniformly bright solar disk approximation.
use std::f64::consts::PI;
/// Sphere in the same Cartesian frame and length units as the observer.
#[derive(Debug, Clone, Copy)]
pub struct Sphere {
    pub center: [f64; 3],
    pub radius: f64,
}
/// Shadow geometry.
#[derive(Debug, Clone, Copy)]
pub enum ShadowModel {
    Disk,
    Cylinder,
}
/// Geometric eclipse classification.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EclipseKind {
    Clear,
    Partial,
    Total,
    Annular,
}
/// Visible fraction and classification.
#[derive(Debug, Clone, Copy)]
pub struct Visibility {
    pub visible_fraction: f64,
    pub kind: EclipseKind,
}
/// Invalid, intersecting, or numerically unrepresentable geometry.
#[derive(Debug, Clone, Copy)]
pub struct InvalidGeometry;
impl std::fmt::Display for InvalidGeometry {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("invalid eclipse geometry")
    }
}
impl std::error::Error for InvalidGeometry {}
fn segment(angle: f64) -> f64 {
    if angle.abs() < 0.001 {
        let x = angle * angle;
        angle * x * (2.0 / 3.0 - 2.0 * x / 15.0 + 4.0 * x * x / 315.0)
    } else {
        angle - angle.sin() * angle.cos()
    }
}
/// Evaluate visibility. Spheres must not intersect, and the observer must lie outside each.
pub fn visibility(
    observer: [f64; 3],
    sun: Sphere,
    occultor: Sphere,
    model: ShadowModel,
) -> Result<Visibility, InvalidGeometry> {
    if observer
        .iter()
        .chain(sun.center.iter())
        .chain(occultor.center.iter())
        .any(|x| !x.is_finite())
        || !sun.radius.is_finite()
        || !occultor.radius.is_finite()
        || sun.radius <= 0.0
        || occultor.radius <= 0.0
    {
        return Err(InvalidGeometry);
    }
    let s = std::array::from_fn::<_, 3, _>(|i| sun.center[i] - observer[i]);
    let o = std::array::from_fn::<_, 3, _>(|i| occultor.center[i] - observer[i]);
    let norm = |v: [f64; 3]| v[0].hypot(v[1]).hypot(v[2]);
    let ds = norm(s);
    let d = norm(o);
    let between = norm(std::array::from_fn(|i| sun.center[i] - occultor.center[i]));
    if !ds.is_finite()
        || !d.is_finite()
        || !between.is_finite()
        || ds <= sun.radius
        || d <= occultor.radius
        || between <= sun.radius + occultor.radius
    {
        return Err(InvalidGeometry);
    }
    let su = s.map(|x| x / ds);
    let ou = o.map(|x| x / d);
    let dot = (0..3).map(|i| su[i] * ou[i]).sum::<f64>().clamp(-1.0, 1.0);
    let cross = [
        su[1] * ou[2] - su[2] * ou[1],
        su[2] * ou[0] - su[0] * ou[2],
        su[0] * ou[1] - su[1] * ou[0],
    ];
    let sep = norm(cross).atan2(dot);
    let result = |kind, visible_fraction| {
        Ok(Visibility {
            kind,
            visible_fraction,
        })
    };
    if sun.radius / ds == 0.0 || occultor.radius / d == 0.0 {
        return Err(InvalidGeometry);
    }
    if dot <= 0.0 || d >= ds {
        return result(EclipseKind::Clear, 1.0);
    }
    if let ShadowModel::Cylinder = model {
        return if d * norm(cross) < occultor.radius {
            result(EclipseKind::Total, 0.0)
        } else {
            result(EclipseKind::Clear, 1.0)
        };
    }
    let a = (sun.radius / ds).asin();
    let b = (occultor.radius / d).asin();
    if sep >= a + b {
        return result(EclipseKind::Clear, 1.0);
    }
    if sep <= (a - b).abs() {
        return if b >= a {
            result(EclipseKind::Total, 0.0)
        } else {
            result(EclipseKind::Annular, 1.0 - (b / a).powi(2))
        };
    }
    // Scale all angular lengths before squaring so tiny but representable
    // disks retain their relative geometry.
    let scale = a.max(b).max(sep);
    let a = a / scale;
    let b = b / scale;
    let sep = sep / scale;
    if a * a == 0.0 || b * b == 0.0 || sep * sep == 0.0 {
        return Err(InvalidGeometry);
    }
    let ca = ((sep * sep + a * a - b * b) / (2.0 * sep * a)).clamp(-1.0, 1.0);
    let cb = ((sep * sep + b * b - a * a) / (2.0 * sep * b)).clamp(-1.0, 1.0);
    let area = a * a * segment(ca.acos()) + b * b * segment(cb.acos());
    let fraction = (1.0 - area / (PI * a * a)).clamp(0.0, 1.0);
    if !fraction.is_finite() {
        return Err(InvalidGeometry);
    }
    result(EclipseKind::Partial, fraction)
}
