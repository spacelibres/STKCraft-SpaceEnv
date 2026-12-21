//! Arc-length integration of a caller-supplied Cartesian magnetic field.
//! This traces field geometry at a fixed model state, not particle motion.

/// All lengths are metres. Tolerance controls the local step-doubling error
/// and the radial stopping band, not a guaranteed global position error.
#[derive(Debug, Clone, Copy)]
pub struct TraceConfig {
    pub inner_radius_m: f64,
    pub outer_radius_m: f64,
    pub initial_step_m: f64,
    pub min_step_m: f64,
    pub max_step_m: f64,
    pub absolute_tolerance_m: f64,
    pub max_arc_length_m: f64,
    /// Maximum attempted steps, including rejected trials.
    pub max_steps: usize,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TraceDirection {
    Along,
    Against,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TraceStop {
    InnerRadius,
    OuterRadius,
    ArcLength,
    StepLimit,
    StepUnderflow,
}
#[derive(Debug, Clone)]
pub struct FieldLineSample {
    pub position_m: [f64; 3],
    pub field_t: [f64; 3],
    pub arc_length_m: f64,
}
#[derive(Debug, Clone)]
pub struct FieldLine {
    pub samples: Vec<FieldLineSample>,
    pub stop: TraceStop,
}
#[derive(Debug, Clone, PartialEq)]
pub enum TraceError<E> {
    InvalidConfig,
    InvalidSeed,
    InvalidField,
    Evaluation(E),
}
fn norm(v: [f64; 3]) -> f64 {
    v[0].hypot(v[1]).hypot(v[2])
}
fn add(p: [f64; 3], v: [f64; 3], h: f64) -> [f64; 3] {
    std::array::from_fn(|i| p[i] + h * v[i])
}
fn direction<E, F: FnMut([f64; 3]) -> Result<[f64; 3], E>>(
    p: [f64; 3],
    sign: f64,
    f: &mut F,
) -> Result<[f64; 3], TraceError<E>> {
    let b = f(p).map_err(TraceError::Evaluation)?;
    let n = norm(b);
    if !n.is_finite() || n == 0. {
        return Err(TraceError::InvalidField);
    }
    Ok(b.map(|v| sign * v / n))
}
fn rk4<E, F: FnMut([f64; 3]) -> Result<[f64; 3], E>>(
    p: [f64; 3],
    h: f64,
    sign: f64,
    f: &mut F,
) -> Result<[f64; 3], TraceError<E>> {
    let a = direction(p, sign, f)?;
    let b = direction(add(p, a, h / 2.), sign, f)?;
    let c = direction(add(p, b, h / 2.), sign, f)?;
    let d = direction(add(p, c, h), sign, f)?;
    Ok(std::array::from_fn(|i| {
        p[i] + h * (a[i] + 2. * b[i] + 2. * c[i] + d[i]) / 6.
    }))
}
/// Integrate dr/ds = +/- B/|B| with RK4 step doubling and local absolute control.
/// The evaluator must be deterministic for one fixed physical state and valid
/// throughout the configured spherical shell. No missing values are filled.
/// Stops lie within the configured radial tolerance; surfaces are not crossed.
/// Every attempted step counts toward the work limit. Partial lines expose
/// their stopping reason and must not automatically be interpreted as closed.
pub fn trace_field_line<E, F: FnMut([f64; 3]) -> Result<[f64; 3], E>>(
    seed: [f64; 3],
    direction_sign: TraceDirection,
    c: TraceConfig,
    mut field: F,
) -> Result<FieldLine, TraceError<E>> {
    let lengths = [
        c.inner_radius_m,
        c.outer_radius_m,
        c.initial_step_m,
        c.min_step_m,
        c.max_step_m,
        c.absolute_tolerance_m,
        c.max_arc_length_m,
    ];
    if lengths.iter().any(|x| !x.is_finite() || *x <= 0.)
        || c.inner_radius_m >= c.outer_radius_m
        || c.min_step_m > c.initial_step_m
        || c.initial_step_m > c.max_step_m
        || c.absolute_tolerance_m * 2. >= c.outer_radius_m - c.inner_radius_m
        || c.max_steps == 0
    {
        return Err(TraceError::InvalidConfig);
    }
    let r = norm(seed);
    if !r.is_finite() || r < c.inner_radius_m || r > c.outer_radius_m {
        return Err(TraceError::InvalidSeed);
    }
    let sign = if direction_sign == TraceDirection::Along {
        1.
    } else {
        -1.
    };
    direction(seed, sign, &mut field)?;
    let b = field(seed).map_err(TraceError::Evaluation)?;
    let mut samples = vec![FieldLineSample {
        position_m: seed,
        field_t: b,
        arc_length_m: 0.,
    }];
    let mut p = seed;
    let mut arc = 0.;
    let mut h = c.initial_step_m;
    let mut stop = TraceStop::StepLimit;
    for _ in 0..c.max_steps {
        let r = norm(p);
        let inner = r - c.inner_radius_m;
        let outer = c.outer_radius_m - r;
        if inner <= c.absolute_tolerance_m {
            stop = TraceStop::InnerRadius;
            break;
        }
        if outer <= c.absolute_tolerance_m {
            stop = TraceStop::OuterRadius;
            break;
        }
        if arc >= c.max_arc_length_m {
            stop = TraceStop::ArcLength;
            break;
        }
        h = h
            .min(c.max_step_m)
            .min(0.8 * inner.min(outer))
            .min(c.max_arc_length_m - arc);
        if h < c.min_step_m || add(p, [1.; 3], h) == p {
            stop = TraceStop::StepUnderflow;
            break;
        }
        let full = rk4(p, h, sign, &mut field)?;
        let half = rk4(p, h / 2., sign, &mut field)?;
        let two = rk4(half, h / 2., sign, &mut field)?;
        let error = norm(std::array::from_fn(|i| (two[i] - full[i]) / 15.));
        if !error.is_finite() {
            return Err(TraceError::InvalidField);
        }
        let factor = if error == 0. {
            2.
        } else {
            (0.9 * (c.absolute_tolerance_m / error).powf(0.2)).clamp(0.2, 2.)
        };
        if error <= c.absolute_tolerance_m {
            p = two;
            arc += h;
            let b = field(p).map_err(TraceError::Evaluation)?;
            let n = norm(b);
            if !n.is_finite() || n == 0. {
                return Err(TraceError::InvalidField);
            }
            samples.push(FieldLineSample {
                position_m: p,
                field_t: b,
                arc_length_m: arc,
            });
        }
        h *= factor;
    }
    Ok(FieldLine { samples, stop })
}
