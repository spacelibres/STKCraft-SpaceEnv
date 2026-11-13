//! Control-volume binning for supported population queries.
//!
//! A control volume has uniform radial, right-ascension and declination axes.
//! The radial interval selects the volume, while the remaining coordinates select
//! its cell. Indices follow the documented 1-based convention. This module does
//! not manage occupancy bookkeeping or source-symmetry remapping.

use super::master::MasterGrid;

/// Length margin in kilometres used before division by the radial grid step.
///
/// The quotient is (value - min + 1e-8) / step. The shift is a length rather than
/// an index; callers must distinguish the corresponding arc-binning convention.
const LENGTH_MARGIN_KM: f64 = 1.0e-8;

/// Geocentric control volume: three uniform axes of the reference analysis.
///
/// The axis type is the same one the `.prb` header uses, so a volume can be
/// described with `min`, `step` and a bin count without a second convention.
/// The bin count, not the declared `max`, defines each axis' upper edge.
#[derive(Debug, Clone, PartialEq)]
pub struct ControlVolume {
    /// Geocentric distance in km.
    pub radius: MasterGrid,
    /// Right ascension in degrees.
    pub right_ascension: MasterGrid,
    /// Declination in degrees.
    pub declination: MasterGrid,
}

/// Cell of a [`ControlVolume`], 1-based like `ktcpe(2..4)`.
///
/// A component of `0` means the coordinate fell more than one bin below that
/// axis, and a component equal to the axis bin count means it fell at or above
/// the upper edge; both are what `binid_` clamps to. Only the radial component
/// is guaranteed to be inside its axis.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ControlVolumeCell {
    pub radial: usize,
    pub right_ascension: usize,
    pub declination: usize,
}

impl ControlVolume {
    /// Build a volume from its three axes.
    pub fn new(radius: MasterGrid, right_ascension: MasterGrid, declination: MasterGrid) -> Self {
        Self {
            radius,
            right_ascension,
            declination,
        }
    }

    /// Upper edge of the radial axis, km, from the bin count rather than the
    /// declared `max`.
    pub fn outer_radius_km(&self) -> f64 {
        lower_edge(&self.radius, self.radius.cells)
    }

    /// Cell of a geocentric position, or `None` when it is outside the volume.
    ///
    /// `binid_` treats the radial axis as half-open, `r_min <= r < r_max`, and
    /// raises the Fortran error `Invalid Control Volume ID` otherwise; this
    /// returns `None` for that case and for non-finite input. The two direction
    /// axes are clamped instead of rejected, matching the reference.
    pub fn bin(
        &self,
        radius_km: f64,
        right_ascension_deg: f64,
        declination_deg: f64,
    ) -> Option<ControlVolumeCell> {
        if !(radius_km.is_finite()
            && right_ascension_deg.is_finite()
            && declination_deg.is_finite())
        {
            return None;
        }
        if !inside(&self.radius, radius_km) {
            return None;
        }
        Some(ControlVolumeCell {
            radial: bin_index(&self.radius, radius_km)?,
            right_ascension: bin_index(&self.right_ascension, right_ascension_deg)?,
            declination: bin_index(&self.declination, declination_deg)?,
        })
    }
}

/// Lower edge of `index`, 0-based, following `min + i*step`.
fn lower_edge(axis: &MasterGrid, index: usize) -> f64 {
    axis.min + index as f64 * axis.step
}

/// `r_min <= value < r_max`, with the bin count defining `r_max`.
fn inside(axis: &MasterGrid, value: f64) -> bool {
    axis.min <= value && value < lower_edge(axis, axis.cells)
}

/// `binid_`'s index for one axis: `int((margin + value - min) / step) + 1`,
/// truncated toward zero and clamped to `0..=cells`.
fn bin_index(axis: &MasterGrid, value: f64) -> Option<usize> {
    // A non-positive or non-finite step leaves the axis unusable; the NaN case
    // falls through to the `is_finite` check on the quotient below.
    if axis.step <= 0.0 || axis.cells == 0 {
        return None;
    }
    let raw = ((LENGTH_MARGIN_KM + value - axis.min) / axis.step).trunc() + 1.0;
    if !raw.is_finite() {
        return None;
    }
    // `binid_` clamps to [0, nseg]; the reference dimension is the same count.
    Some(raw.clamp(0.0, axis.cells as f64) as usize)
}
