//! Orbit-track sampling and control-volume crossings.
//!
//! The caller supplies 73 samples over one revolution at 5-degree intervals,
//! including the repeated endpoint. Candidate crossings use four-point Lagrange
//! interpolation with nodes -1, 0, 1, 2 and a bounded Newton iteration.
//! This is sampled-track processing, not orbit propagation.
//! The declination-extreme substitution branch is not implemented.

use super::volume::{ControlVolume, ControlVolumeCell};

/// Samples per revolution in the reference (`ns1 = 0x49`).
pub const TRACK_SAMPLES: usize = 73;

/// Angular step between samples, degrees (`df` in `colseg_`).
pub const TRACK_STEP_DEG: f64 = 5.0;

/// Reference Earth radius used by the J2-rate helper, in kilometres.
pub const J2_RATE_EARTH_RADIUS_KM: f64 = 6378.136;

/// Fixed reference scale for the J2-rate helper, in rad/day.
/// It is a model parameter and is not recomputed from a different set of constants.
pub const J2_RATE_REFERENCE: f64 = 0.08691739708;

/// Secular J2 drift of ascending node and argument of perigee, in rad/day.
///
/// The factor is 0.08691739708 * (6378.136/a)^3.5 / (1-e^2)^2.
/// Node rate is -2 * factor * cos(i); perigee rate is factor * (5 cos(i)^2 - 1).
/// Returns None for an invalid element set.
pub fn j2_secular_rates(
    semi_major_km: f64,
    eccentricity: f64,
    inclination_rad: f64,
) -> Option<(f64, f64)> {
    if !(semi_major_km.is_finite()
        && semi_major_km > 0.0
        && eccentricity.is_finite()
        && (0.0..1.0).contains(&eccentricity)
        && inclination_rad.is_finite())
    {
        return None;
    }
    let ratio = J2_RATE_EARTH_RADIUS_KM / semi_major_km;
    let factor = J2_RATE_REFERENCE * ratio.powf(3.5) / (1.0 - eccentricity * eccentricity).powi(2);
    let (_, cos_i) = inclination_rad.sin_cos();
    Some((-2.0 * factor * cos_i, factor * (5.0 * cos_i * cos_i - 1.0)))
}

/// Newton iteration cap in `orbgeo_`.
const NEWTON_ITERATIONS: usize = 200;

/// Newton stop threshold on the parameter increment.
const NEWTON_TOLERANCE: f64 = 0.01;

/// Control-volume axis a crossing is searched on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TrackAxis {
    Radius,
    Declination,
    RightAscension,
}

/// One point of the track over a single revolution.
///
/// The table is the caller's: `anomaly_rad` is the parameter the samples are
/// stepped in (the reference uses true anomaly), and `time_s` is the elapsed
/// time from the same origin. Angles are radians, the radius is kilometres.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TrackSample {
    pub anomaly_rad: f64,
    pub time_s: f64,
    pub radius_km: f64,
    pub declination_rad: f64,
    pub right_ascension_rad: f64,
}

/// A grid level crossed by the track.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TrackCrossing {
    /// The crossed level, in the axis' own units.
    pub level: f64,
    /// Track parameter at the crossing, radians.
    pub anomaly_rad: f64,
    /// Elapsed time at the crossing, seconds.
    pub time_s: f64,
}

impl TrackSample {
    fn value(&self, axis: TrackAxis) -> f64 {
        match axis {
            TrackAxis::Radius => self.radius_km,
            TrackAxis::Declination => self.declination_rad,
            TrackAxis::RightAscension => self.right_ascension_rad,
        }
    }
}

/// Levels of one axis crossed by the track, in segment order.
///
/// `samples` must hold one revolution: `TRACK_SAMPLES` points whose last entry
/// repeats the first at `+2π` and `+T`. The axis is split into `bins` equal
/// bands starting at `min`; levels are the band edges `min + l*step`.
pub fn crossings(
    samples: &[TrackSample],
    axis: TrackAxis,
    min: f64,
    step: f64,
    bins: usize,
) -> Vec<TrackCrossing> {
    let mut out = Vec::new();
    if samples.len() < 5 || bins == 0 || !step.is_finite() || step <= 0.0 {
        return out;
    }
    let distinct = samples.len() - 1;
    let max = min + step * bins as f64;
    let mid = 0.5 * (min + max);
    let half = 0.5 * (max - min);
    let period = samples[distinct].time_s - samples[0].time_s;
    let tau = std::f64::consts::TAU;

    for segment in 0..distinct {
        let mut anomaly = [0.0f64; 4];
        let mut time = [0.0f64; 4];
        let mut value = [0.0f64; 4];
        for (slot, offset) in [-1i64, 0, 1, 2].iter().enumerate() {
            let index = (segment as i64 + offset).rem_euclid(distinct as i64) as usize;
            let sample = samples[index];
            anomaly[slot] = sample.anomaly_rad;
            time[slot] = sample.time_s;
            value[slot] = sample.value(axis);
        }

        // Unwrap the parameter and the clock so the four points are monotonic.
        for slot in 0..4 {
            if (anomaly[slot] - anomaly[0]).abs() > std::f64::consts::PI {
                if anomaly[slot] >= 0.0 {
                    anomaly[slot] += tau;
                    time[slot] += period;
                } else {
                    anomaly[slot] -= tau;
                    time[slot] -= period;
                }
            }
        }
        // Right ascension wraps the same way; the other axes do not.
        if axis == TrackAxis::RightAscension {
            for slot in 0..4 {
                if (value[slot] - value[0]).abs() > std::f64::consts::PI {
                    value[slot] += if value[slot] <= value[0] { tau } else { -tau };
                }
            }
        }

        // The interior samples bound the segment. Right-ascension bounds are reduced
        // to (-pi, pi] for the band check; level indices use the unreduced bounds.
        let low = value[1].min(value[2]);
        let high = value[1].max(value[2]);
        let (test_low, test_high) = if axis == TrackAxis::RightAscension {
            (wrap_pi(low), wrap_pi(high))
        } else {
            (low, high)
        };
        let touches = (test_high - mid).abs() < half || (test_low - mid).abs() < half;
        let spans = test_low < mid - half && mid + half < test_high;
        if !touches && !spans {
            continue;
        }

        let (first, last, mut level) = if touches {
            let first = ((low + step - min) / step) as i64;
            let last = ((high - min) / step) as i64;
            (first, last, (first - 1) as f64 * step + min)
        } else {
            (1i64, bins as i64 + 1, min - step)
        };
        let count = last - first + 1;
        if count <= 0 {
            continue;
        }

        for _ in 0..count {
            level += step;
            let mut parameter = 0.0f64;
            let mut weights = [0.0f64; 4];
            for _ in 0..NEWTON_ITERATIONS {
                let (x, slope) = interpolate(&value, parameter, &mut weights);
                let delta = (x - level) / slope;
                parameter -= delta;
                if !delta.is_finite() || delta.abs() < NEWTON_TOLERANCE {
                    break;
                }
            }
            if !(0.0..=1.0).contains(&parameter) {
                continue;
            }
            let anomaly_at = lagrange(&anomaly, &weights);
            let time_at = lagrange(&time, &weights);
            out.push(TrackCrossing {
                level,
                anomaly_rad: anomaly_at.rem_euclid(tau),
                time_s: time_at.rem_euclid(period),
            });
        }
    }
    out
}

/// Four-point Lagrange interpolation through samples i-1 through i+2.
/// The parameter is relative to the second sample, and nodes are -1, 0, 1, 2.
/// The return value includes the derivative.
fn interpolate(value: &[f64; 4], parameter: f64, weights: &mut [f64; 4]) -> (f64, f64) {
    let minus_one = parameter - 1.0;
    let minus_two = parameter - 2.0;
    let plus_one = parameter + 1.0;

    weights[0] = -(minus_two * minus_one * parameter) / 6.0;
    weights[1] = (minus_two * minus_one * plus_one) / 2.0;
    weights[2] = -(minus_two * parameter * plus_one) / 2.0;
    weights[3] = (plus_one * parameter * minus_one) / 6.0;

    let at = weights[0] * value[0]
        + weights[1] * value[1]
        + weights[2] * value[2]
        + weights[3] * value[3];

    let derivative = value[0] * (parameter * (1.0 - 0.5 * parameter) - 1.0 / 3.0)
        + value[1] * (parameter * (1.5 * parameter - 2.0) - 0.5)
        + value[2] * (1.0 + (1.0 - 1.5 * parameter) * parameter)
        + value[3] * (0.5 * parameter * parameter - 1.0 / 6.0);

    (at, derivative)
}

fn lagrange(value: &[f64; 4], weights: &[f64; 4]) -> f64 {
    weights[0] * value[0] + weights[1] * value[1] + weights[2] * value[2] + weights[3] * value[3]
}

/// Reduce an angle into `(-π, π]`, as `orbgeo_` does with `fmod` before the
/// right-ascension band test.
fn wrap_pi(angle: f64) -> f64 {
    let wrapped = angle.rem_euclid(std::f64::consts::TAU);
    if wrapped > std::f64::consts::PI {
        wrapped - std::f64::consts::TAU
    } else {
        wrapped
    }
}

/// Position of the track at an arbitrary parameter.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TrackPosition {
    pub radius_km: f64,
    pub right_ascension_rad: f64,
    pub declination_rad: f64,
}

/// One target cell produced by the arc pass.
///
/// `previous_occupant` is `colseg_`'s `koccpt` entry: the index of the cell
/// that previously fell in the same grid position, or `None` for the first.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ArcCell {
    /// Grid cell of the position at the interval midpoint.
    pub cell: ControlVolumeCell,
    /// Midpoint true anomaly of the interval, `(a0 + a1) / 2`.
    pub anomaly_rad: f64,
    /// That midpoint position, which is what `colseg_` writes into `rc`.
    pub position: TrackPosition,
    /// `Δt / T` of the interval, the quantity `colseg_` compares with `ptmin`.
    pub period_fraction: f64,
    pub previous_occupant: Option<usize>,
}

/// Target cells generated by one arc, the deterministic part of `colseg_`.
///
/// The reference sorts the crossings of all three axes, then evaluates the
/// track at the midpoint of every pair of consecutive crossings, bins that
/// position, and records which cell occupied the same grid position before
/// (`koccby` / `koccpt`). The event list opens at the start of the revolution
/// (anomaly 0); the reference does not append a closing event, so an arc with
/// `n` crossings yields `n` intervals. `orbgeo_` returns those `n + 1` events and
/// `colseg_` walks `1..n`, which is what the official `rc` records show: their
/// first entry is the midpoint between anomaly 0 and the first crossing.
///
/// `position_at` is the caller's orbit model: this crate never propagates, so
/// the sample table and the evaluator both come from outside.
///
/// `minimum_period_fraction` is the per-volume `ptmin` gate: intervals shorter
/// than that fraction of the revolution are skipped.
pub fn arc_cells(
    samples: &[TrackSample],
    volume: &ControlVolume,
    minimum_period_fraction: f64,
    position_at: impl Fn(f64) -> TrackPosition,
) -> Vec<ArcCell> {
    let mut events: Vec<TrackCrossing> = Vec::new();
    for axis in [
        TrackAxis::Radius,
        TrackAxis::Declination,
        TrackAxis::RightAscension,
    ] {
        let (min, step, bins) = axis_grid(volume, axis);
        events.extend(crossings(samples, axis, min, step, bins));
    }
    let Some(last) = samples.last() else {
        return Vec::new();
    };
    let period = last.time_s - samples[0].time_s;
    if !period.is_finite() || period <= 0.0 {
        return Vec::new();
    }
    // The event list opens at the start of the revolution. The reference does
    // not append a closing `2π` event: `orbgeo_` returns `neo` events, `colseg_`
    // walks `1..neo-1`, and the official `rc` records begin with the midpoint
    // between anomaly 0 and the first crossing.
    events.push(TrackCrossing {
        level: 0.0,
        anomaly_rad: 0.0,
        time_s: 0.0,
    });
    events.sort_by(|a, b| {
        a.time_s
            .partial_cmp(&b.time_s)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let mut occupied: std::collections::HashMap<(usize, usize, usize), usize> =
        std::collections::HashMap::new();
    let mut out = Vec::new();
    for pair in events.windows(2) {
        let fraction = (pair[1].time_s - pair[0].time_s) / period;
        if fraction < minimum_period_fraction {
            continue;
        }
        let anomaly = pair[0].anomaly_rad + 0.5 * (pair[1].anomaly_rad - pair[0].anomaly_rad);
        let position = position_at(anomaly);
        let Some(cell) = volume.bin(
            position.radius_km,
            position.right_ascension_rad.to_degrees(),
            position.declination_rad.to_degrees(),
        ) else {
            continue;
        };
        let key = (cell.radial, cell.right_ascension, cell.declination);
        let previous_occupant = occupied.insert(key, out.len());
        out.push(ArcCell {
            cell,
            anomaly_rad: anomaly,
            position,
            period_fraction: fraction,
            previous_occupant,
        });
    }
    out
}

/// Axis bounds in the units the track uses.
///
/// [`ControlVolume`] carries the angular axes in degrees because that is what
/// [`ControlVolume::bin`] takes, while a [`TrackSample`] holds radians; the
/// conversion happens here so both sides stay in their own convention.
fn axis_grid(volume: &ControlVolume, axis: TrackAxis) -> (f64, f64, usize) {
    match axis {
        TrackAxis::Radius => (volume.radius.min, volume.radius.step, volume.radius.cells),
        TrackAxis::Declination => (
            volume.declination.min.to_radians(),
            volume.declination.step.to_radians(),
            volume.declination.cells,
        ),
        TrackAxis::RightAscension => (
            volume.right_ascension.min.to_radians(),
            volume.right_ascension.step.to_radians(),
            volume.right_ascension.cells,
        ),
    }
}
