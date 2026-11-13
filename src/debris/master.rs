use core::fmt;
use std::path::Path;

use stkcraft_time::UtcDateTime;

const HEADER_MAGIC: &[u8] = b"# probtab dimensions";
const RECORD_BYTES: usize = 10;
const BLOCK_SHIFT: usize = 141;
const COUNT_ENTRIES: usize = 392;
const DENSITY_BASE: usize = 142;
const ALTITUDE_LAYERS: usize = 250;
const DIAMETER_CLASSES: usize = 70;
const DECLINATION_CELLS: usize = 90;
const VALUES_PER_LAYER: usize = DIAMETER_CLASSES * DECLINATION_CELLS;
const BIT_MILLION: u32 = 1_000_000;
const KPRB1_BITS: usize = 22;
const KPRB2_BITS: usize = 30;
const SENTINEL: f64 = 1.00001;

/// A monthly MASTER population epoch.
///
/// MASTER names its files `cond_YYYYMMDD_00_<cv>.prb`. The date in the file
/// name is the population epoch; the `population_source` line inside the
/// header names the input catalogue and can differ, so it is not used here.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PopulationEpoch {
    pub year: i32,
    pub month: u8,
}

impl PopulationEpoch {
    pub fn new(year: i32, month: u8) -> Option<Self> {
        if (1..=12).contains(&month) && year > 0 {
            Some(Self { year, month })
        } else {
            None
        }
    }

    /// Read the epoch from a MASTER file name or stem.
    pub fn parse_file_name(name: &str) -> Option<Self> {
        let stem = Path::new(name)
            .file_name()
            .and_then(|value| value.to_str())
            .unwrap_or(name);
        for token in stem.split(|character: char| !character.is_ascii_digit()) {
            if token.len() == 8 {
                let year = token[0..4].parse::<i32>().ok()?;
                let month = token[4..6].parse::<u8>().ok()?;
                let day = token[6..8].parse::<u8>().ok()?;
                if day == 0 {
                    continue;
                }
                return Self::new(year, month);
            }
        }
        None
    }

    /// True when the civil UTC date falls in this monthly population.
    pub fn covers(&self, utc: &UtcDateTime) -> bool {
        utc.year == self.year && utc.month == self.month
    }
}

/// One axis of the population grid.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MasterGrid {
    pub min: f64,
    pub max: f64,
    pub step: f64,
    pub cells: usize,
}

impl MasterGrid {
    /// Lower edge of a cell, using MASTER's `min + i*step` convention.
    pub fn value(&self, index: usize) -> Option<f64> {
        if index >= self.cells {
            return None;
        }
        Some(self.min + index as f64 * self.step)
    }
}

/// One of the five population dimensions.
///
/// The indices carried by a probability row are 1-based. For the diameter
/// dimension the header range is only a global envelope: MASTER subdivides
/// each of the 70 diameter classes separately, so a diameter value must be
/// read from the class thresholds rather than from this global axis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MasterBin {
    pub min: f64,
    pub max: f64,
    pub log: bool,
    pub cells: usize,
}

impl MasterBin {
    /// Physical value of a 1-based grid index, using MASTER's
    /// `min + (i - 1) * (max - min) / cells` convention.
    ///
    /// Returns `None` for an index outside `1..=cells`. The value is raised
    /// to the power of ten when the dimension is logarithmic. This is the
    /// correct mapping for perigee, eccentricity, inclination and argument
    /// of periapsis; the diameter axis needs the per-class thresholds.
    pub fn value(&self, index: u32) -> Option<f64> {
        if index == 0 || index as usize > self.cells {
            return None;
        }
        let value = self.min + (index as f64 - 1.0) * (self.max - self.min) / self.cells as f64;
        Some(if self.log { 10f64.powf(value) } else { value })
    }
}

/// The five grid indices carried by a probability-table row.
///
/// All values are 1-based in the file; zero means the row carries no index.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct PopulationIndices {
    pub perigee: u32,
    pub eccentricity: u32,
    pub inclination: u32,
    pub diameter: u32,
    pub aop: u32,
}

/// One row of a diameter-class probability table.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProbabilityRow {
    pub cumulative_probability: f64,
    /// Decoded unnormalized statistical weight (legacy field name).
    /// The cumulative probability is this weight divided by the column
    /// denominator and accumulated over the column. Its physical generation
    /// chain is not established; summing it is not a global object count.
    pub objects: f64,
    pub kprb1: u32,
    pub kprb2: u32,
    pub indices: PopulationIndices,
}

/// Probability-table rows for one of the 70 diameter classes.
#[derive(Debug, Clone, PartialEq)]
pub struct ProbabilityColumn {
    pub diameter_class: usize,
    pub rows: Vec<ProbabilityRow>,
}

/// A sampled object's orbit and diameter, used to locate a probability row.
///
/// The values are the object's semi-major axis, eccentricity, inclination
/// and diameter. The perigee radius is derived as `a * (1 - e)`; this is a
/// data-lookup helper, not an orbit propagation routine.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MasterOrbitSample {
    pub semi_major_axis_km: f64,
    pub eccentricity: f64,
    pub inclination_deg: f64,
    pub diameter_m: f64,
}

/// A probability-table row matched to an orbit sample.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MatchedProbabilityRow {
    /// 1-based diameter class, as in [`ProbabilityColumn::diameter_class`].
    pub diameter_class: usize,
    /// 0-based row index inside the column, including the empty first row.
    pub row_index: usize,
    /// Decoded unnormalized statistical weight (legacy field name).
    /// Its physical generation chain is not established; this is not a
    /// directly summable global object count.
    pub objects: f64,
    pub indices: PopulationIndices,
    /// Diameter of the row's own 5-D cell, from the per-class sub-grid.
    pub diameter_m: Option<f64>,
}

/// Text fields read from the population header.
#[derive(Debug, Clone, PartialEq)]
pub struct MasterHeader {
    pub file_version: i64,
    pub source_id: i64,
    pub control_volume_id: i64,
    pub control_volume_count: i64,
    pub population_source: String,
    /// Number of discrete population samples, not their summed physical weight.
    pub objects_total: u64,
    /// Number of discrete samples in this control volume; not a global object count.
    pub objects_in_volume: u64,
    /// Native `(rhoprb, expprb)` parameters from this file's header.
    /// The inspected MASTER 8.2.3 mass-limit branch uses
    /// `D = (6 * m / (pi * rhoprb))^(1 / expprb)`, with m in kg and D in m.
    /// These source/epoch parameters do not specify every particle's material.
    pub diameter_to_mass: (f64, f64),
    pub dimensions: usize,
    pub diameter_classes: usize,
    pub altitude_km: MasterGrid,
    pub declination_deg: MasterGrid,
    pub right_ascension_deg: MasterGrid,
    pub bins: [MasterBin; 5],
    pub probability_rows: u64,
}

impl MasterHeader {
    /// Discrete input catalogue sample count, without population weights.
    pub fn sample_count_total(&self) -> u64 {
        self.objects_total
    }
    /// Discrete samples assigned to this control volume.
    pub fn sample_count_in_volume(&self) -> u64 {
        self.objects_in_volume
    }
}

/// Precision used when decoding spatial density (probability data stays f64).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DensityPrecision {
    /// MASTER `spdrd` / `int2flt` mode 1: round to f32, then return as f64.
    #[default]
    NativeFloat32,
    /// Mathematical quantization-code value without the native f32 rounding.
    QuantizedFloat64,
}

/// A parsed MASTER population.
///
/// Loads the header, the spatial-density layers and the diameter thresholds.
/// All referenced blocks are validated on construction, including probability
/// rows. This reader does not implement the flux algorithm.
#[derive(Debug, Clone)]
pub struct MasterPopulation {
    header: MasterHeader,
    epoch: PopulationEpoch,
    payload: Vec<u8>,
    counts: Vec<u32>,
    starts: Vec<u32>,
    diameter_thresholds_m: Vec<f64>,
    denominators: Vec<f64>,
}

impl MasterPopulation {
    /// Parse only the text header of a population file.
    ///
    /// Useful for inventory work: it reads the 20 ASCII lines in front of the
    /// bit-packed payload and skips the 250 density layers and the probability
    /// table, so a directory of population files can be summarised without
    /// decoding them.
    pub fn header_from_bytes(bytes: &[u8]) -> Result<MasterHeader, MasterError> {
        parse_header(bytes).map(|(header, _)| header)
    }

    /// Parse a population file.
    ///
    /// `epoch` comes from the file name; see [`PopulationEpoch::parse_file_name`].
    pub fn from_bytes(bytes: Vec<u8>, epoch: PopulationEpoch) -> Result<Self, MasterError> {
        let (header, payload_offset) = parse_header(&bytes)?;
        if header.diameter_classes != DIAMETER_CLASSES {
            return Err(MasterError::UnsupportedLayout {
                message: "only 70 diameter classes are supported",
            });
        }
        if header.dimensions != 5 {
            return Err(MasterError::UnsupportedLayout {
                message: "only the five-dimensional population is supported",
            });
        }
        let payload = &bytes[payload_offset..];
        let counts = read_array(payload, 0, 31, COUNT_ENTRIES)?;
        let starts = read_array(payload, 152, 31, COUNT_ENTRIES)?;

        let threshold_start = array_block(&starts, 140)?;
        let threshold_codes = read_array(payload, threshold_start, 25, counts[140] as usize)?;
        let diameter_thresholds_m = expand(&threshold_codes, DIAMETER_CLASSES)?;

        let denominator_block = array_block(&starts, 141)?;
        let denominator_codes = read_array(payload, denominator_block, 25, counts[141] as usize)?;
        let denominators = expand(&denominator_codes, DIAMETER_CLASSES)?;

        let population = Self {
            header,
            epoch,
            payload: payload.to_vec(),
            counts,
            starts,
            diameter_thresholds_m,
            denominators,
        };
        // Validate every referenced block; legal gaps and trailing opaque bytes
        // are deliberately not required to be referenced or zero-filled.
        for layer in 0..ALTITUDE_LAYERS {
            population.layer(layer)?;
        }
        for class in 0..DIAMETER_CLASSES {
            population.column(class)?;
        }
        Ok(population)
    }

    pub fn header(&self) -> &MasterHeader {
        &self.header
    }

    pub fn epoch(&self) -> PopulationEpoch {
        self.epoch
    }

    /// True when the civil UTC date falls in this monthly population.
    pub fn covers_utc(&self, utc: &UtcDateTime) -> bool {
        self.epoch.covers(utc)
    }

    /// Diameter thresholds for the 70 classes, metres.
    pub fn diameter_thresholds_m(&self) -> &[f64] {
        &self.diameter_thresholds_m
    }

    /// Number of altitude layers stored in the file (always 250).
    pub fn altitude_layer_count(&self) -> usize {
        ALTITUDE_LAYERS
    }

    /// Number of non-empty altitude layers.
    pub fn non_empty_layer_count(&self) -> usize {
        (0..ALTITUDE_LAYERS)
            .filter(|index| !self.is_layer_empty(*index))
            .count()
    }

    /// True when the layer carries no density.
    pub fn is_layer_empty(&self, layer: usize) -> bool {
        if layer >= ALTITUDE_LAYERS {
            return true;
        }
        // Construction has already validated these immutable blocks.
        self.layer(layer)
            .expect("validated density block")
            .iter()
            .all(|value| *value == 0.0)
    }

    /// Lower edge of the altitude layer, km.
    pub fn altitude_km(&self, layer: usize) -> Option<f64> {
        if layer >= ALTITUDE_LAYERS {
            return None;
        }
        Some(self.header.altitude_km.min + layer as f64 * self.header.altitude_km.step)
    }

    /// Lower edge of the declination cell, degrees.
    pub fn declination_deg(&self, index: usize) -> Option<f64> {
        self.header.declination_deg.value(index)
    }

    /// One altitude layer as `70 x 90` values, diameter index fastest.
    /// Values are per-diameter-bin density contributions in km^-3, not a
    /// cumulative-above-threshold table or a density per unit diameter.
    /// Native spdrd reverse-sums these bin contributions into its cumulative
    /// working array. Uses f32 rounding promoted to f64; see [`Self::layer_with_precision`].
    pub fn layer(&self, layer: usize) -> Result<Vec<f64>, MasterError> {
        self.layer_with_precision(layer, DensityPrecision::NativeFloat32)
    }

    /// Decode density with explicit native or mathematical-code precision.
    pub fn layer_with_precision(
        &self,
        layer: usize,
        precision: DensityPrecision,
    ) -> Result<Vec<f64>, MasterError> {
        if layer >= ALTITUDE_LAYERS {
            return Err(MasterError::LayerOutOfRange { layer });
        }
        let codes = self.layer_codes(layer)?;
        let mut values = expand(&codes, VALUES_PER_LAYER)?;
        if precision == DensityPrecision::NativeFloat32 {
            for value in &mut values {
                *value = f64::from(*value as f32);
            }
        }
        if values.len() != VALUES_PER_LAYER {
            return Err(MasterError::UnexpectedLayerLength {
                layer,
                expected: VALUES_PER_LAYER,
                actual: values.len(),
            });
        }
        Ok(values)
    }

    /// Spatial density in one cell, `1/km^3`.
    ///
    /// The layout is MASTER's Fortran order: diameter index varies fastest.
    /// This decodes the altitude layer on each call; use [`Self::layer`] when
    /// reading many cells from the same layer.
    pub fn density(
        &self,
        layer: usize,
        diameter_index: usize,
        declination_index: usize,
    ) -> Result<f64, MasterError> {
        if diameter_index >= DIAMETER_CLASSES {
            return Err(MasterError::IndexOutOfRange {
                name: "diameter",
                index: diameter_index,
                limit: DIAMETER_CLASSES,
            });
        }
        if declination_index >= DECLINATION_CELLS {
            return Err(MasterError::IndexOutOfRange {
                name: "declination",
                index: declination_index,
                limit: DECLINATION_CELLS,
            });
        }
        let values = self.layer(layer)?;
        Ok(values[diameter_index + DIAMETER_CLASSES * declination_index])
    }

    /// Normalisation denominators for the 70 probability columns.
    pub fn denominators(&self) -> &[f64] {
        &self.denominators
    }

    /// Total number of probability-table rows across all 70 classes.
    pub fn probability_row_count(&self) -> usize {
        (0..DIAMETER_CLASSES)
            .map(|class| self.counts[2 * class + 1] as usize)
            .sum()
    }

    /// Decode the probability table for one diameter class (`0..70`).
    ///
    /// The cumulative probability is the running sum of expanded weights over
    /// the class denominator; the final row is the closed-interval terminator
    /// `1.00001`. `kprb1`/`kprb2` carry the five grid indices for the row.
    pub fn column(&self, diameter_class: usize) -> Result<ProbabilityColumn, MasterError> {
        if diameter_class >= DIAMETER_CLASSES {
            return Err(MasterError::IndexOutOfRange {
                name: "diameter class",
                index: diameter_class,
                limit: DIAMETER_CLASSES,
            });
        }
        let x_count = self.counts[2 * diameter_class] as usize;
        let k_count = self.counts[2 * diameter_class + 1] as usize;
        let x_block = array_block(&self.starts, 2 * diameter_class)?;
        let k1_block = array_block(&self.starts, 2 * diameter_class + 1)?;
        let k2_block = k1_block + (k_count * KPRB1_BITS).div_ceil(80);

        let x_codes = read_array(&self.payload, x_block, 25, x_count)?;
        let k1 = read_array(&self.payload, k1_block, KPRB1_BITS, k_count)?;
        let k2 = read_array(&self.payload, k2_block, KPRB2_BITS, k_count)?;
        let weights = expand(&x_codes, k_count)?;
        if weights.len() != k_count {
            return Err(MasterError::UnexpectedColumnLength {
                column: diameter_class + 1,
                expected: k_count,
                actual: weights.len(),
            });
        }

        let denominator = self.denominators[diameter_class];
        if denominator == 0.0 && weights.iter().any(|weight| *weight > 0.0) {
            return Err(MasterError::InvalidData {
                message: "positive weights have zero denominator",
            });
        }
        let mut cumulative = 0.0;
        let mut rows = Vec::with_capacity(k_count);
        for index in 0..k_count {
            if denominator != 0.0 {
                cumulative += weights[index] / denominator;
            }
            let kprb1 = k1[index];
            let kprb2 = k2[index];
            if (kprb1 == 0) != (kprb2 == 0) {
                return Err(MasterError::InvalidData {
                    message: "inconsistent zero cross-reference words",
                });
            }
            let indices = split_kprb(
                kprb1,
                kprb2,
                self.header.bins[0].cells as u32,
                self.header.bins[2].cells as u32,
                self.header.bins[4].cells as u32,
            );
            for (index, bin) in [
                indices.perigee,
                indices.eccentricity,
                indices.inclination,
                indices.diameter,
                indices.aop,
            ]
            .into_iter()
            .zip(self.header.bins)
            {
                if index as usize > bin.cells {
                    return Err(MasterError::InvalidData {
                        message: "cross-reference exceeds population grid",
                    });
                }
            }
            rows.push(ProbabilityRow {
                cumulative_probability: cumulative,
                objects: weights[index],
                kprb1,
                kprb2,
                indices,
            });
        }
        if rows.len() > 1 {
            if let Some(last) = rows.last_mut() {
                last.cumulative_probability = SENTINEL;
            }
        }
        Ok(ProbabilityColumn {
            diameter_class: diameter_class + 1,
            rows,
        })
    }

    /// Find probability rows whose five-dimensional cell matches an orbit.
    ///
    /// This is a data lookup, not a flux calculation. It derives the perigee
    /// radius from `a * (1 - e)`, maps the four dimensional values to the
    /// header grid, and returns rows with identical 5-D indices. The fifth
    /// index (argument of periapsis) is intentionally not constrained because
    /// the sampled orbit does not carry it.
    pub fn rows_for_orbit(
        &self,
        orbit: &MasterOrbitSample,
    ) -> Result<Vec<MatchedProbabilityRow>, MasterError> {
        self.rows_for_orbit_near(orbit, 0)
    }

    /// Like [`Self::rows_for_orbit`], but accepts a cell tolerance.
    ///
    /// A tolerance of one cell accommodates rounding in a printed orbit or a
    /// value exactly on a bin edge. The returned rows are not interpolated.
    pub fn rows_for_orbit_near(
        &self,
        orbit: &MasterOrbitSample,
        tolerance: u32,
    ) -> Result<Vec<MatchedProbabilityRow>, MasterError> {
        if !(orbit.semi_major_axis_km.is_finite() && orbit.semi_major_axis_km > 0.0) {
            return Err(MasterError::InvalidOrbit {
                message: "semi-major axis must be positive",
            });
        }
        if !(orbit.eccentricity.is_finite() && orbit.eccentricity > 0.0 && orbit.eccentricity < 1.0)
        {
            return Err(MasterError::InvalidOrbit {
                message: "eccentricity must be in (0, 1)",
            });
        }
        if !(orbit.inclination_deg.is_finite() && (0.0..=180.0).contains(&orbit.inclination_deg)) {
            return Err(MasterError::InvalidOrbit {
                message: "inclination must be in [0, 180] degrees",
            });
        }
        if !(orbit.diameter_m.is_finite() && orbit.diameter_m > 0.0) {
            return Err(MasterError::InvalidOrbit {
                message: "diameter must be positive",
            });
        }

        let perigee_km = orbit.semi_major_axis_km * (1.0 - orbit.eccentricity);
        let perigee =
            grid_index(&self.header.bins[0], perigee_km).ok_or(MasterError::InvalidOrbit {
                message: "perigee is outside the population grid",
            })?;
        let eccentricity = grid_index(&self.header.bins[1], orbit.eccentricity).ok_or(
            MasterError::InvalidOrbit {
                message: "eccentricity is outside the population grid",
            },
        )?;
        let inclination = grid_index(&self.header.bins[2], orbit.inclination_deg).ok_or(
            MasterError::InvalidOrbit {
                message: "inclination is outside the population grid",
            },
        )?;
        let class = self
            .diameter_class(orbit.diameter_m)
            .ok_or(MasterError::InvalidOrbit {
                message: "diameter is below the smallest population class",
            })?;
        let diameter =
            self.diameter_sub_index(class, orbit.diameter_m)
                .ok_or(MasterError::InvalidOrbit {
                    message: "diameter is outside its class bounds",
                })?;

        let column = self.column(class)?;
        let mut matches = Vec::new();
        for (row_index, row) in column.rows.iter().enumerate() {
            if near(row.indices.perigee, perigee, tolerance)
                && near(row.indices.eccentricity, eccentricity, tolerance)
                && near(row.indices.inclination, inclination, tolerance)
                && near(row.indices.diameter, diameter, tolerance)
            {
                matches.push(MatchedProbabilityRow {
                    diameter_class: class + 1,
                    row_index,
                    objects: row.objects,
                    indices: row.indices,
                    diameter_m: self.diameter_for_index(class, row.indices.diameter),
                });
            }
        }
        Ok(matches)
    }

    fn diameter_class(&self, diameter_m: f64) -> Option<usize> {
        let count = self
            .diameter_thresholds_m
            .partition_point(|threshold| *threshold <= diameter_m);
        if count == 0 {
            return None;
        }
        Some((count - 1).min(DIAMETER_CLASSES - 1))
    }

    fn diameter_bounds(&self, class: usize) -> Option<(f64, f64)> {
        let lower = *self.diameter_thresholds_m.get(class)?;
        let upper = self
            .diameter_thresholds_m
            .get(class + 1)
            .copied()
            .unwrap_or_else(|| 10f64.powf(self.header.bins[3].max));
        Some((lower, upper))
    }

    fn diameter_sub_index(&self, class: usize, diameter_m: f64) -> Option<u32> {
        let bin = self.header.bins[3];
        let (lower, upper) = self.diameter_bounds(class)?;
        sub_index(bin.min, lower, upper, bin.cells, diameter_m)
    }

    fn diameter_for_index(&self, class: usize, index: u32) -> Option<f64> {
        if index == 0 {
            return None;
        }
        let bin = self.header.bins[3];
        let (lower, upper) = self.diameter_bounds(class)?;
        let lo = lower.log10().max(bin.min);
        let hi = upper.log10();
        if hi <= lo {
            return None;
        }
        let value = lo + (index as f64 - 1.0) * (hi - lo) / bin.cells as f64;
        Some(10f64.powf(value))
    }

    fn layer_codes(&self, layer: usize) -> Result<Vec<u32>, MasterError> {
        let index = DENSITY_BASE + layer;
        let count = self.counts[index] as usize;
        let block = array_block(&self.starts, index)?;
        read_array(&self.payload, block, 25, count)
    }
}

/// Failure while reading a MASTER population.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MasterError {
    InvalidData {
        message: &'static str,
    },
    NotMasterFile,
    TruncatedHeader,
    InvalidHeaderLine {
        line: usize,
    },
    InvalidNumber {
        line: usize,
        token: String,
    },
    UnsupportedLayout {
        message: &'static str,
    },
    InvalidOrbit {
        message: &'static str,
    },
    TruncatedPayload {
        needed: usize,
        available: usize,
    },
    LayerOutOfRange {
        layer: usize,
    },
    IndexOutOfRange {
        name: &'static str,
        index: usize,
        limit: usize,
    },
    UnexpectedLayerLength {
        layer: usize,
        expected: usize,
        actual: usize,
    },
    UnexpectedColumnLength {
        column: usize,
        expected: usize,
        actual: usize,
    },
}

impl fmt::Display for MasterError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidData { message } => write!(f, "invalid MASTER data: {message}"),
            Self::NotMasterFile => write!(f, "file is not a MASTER probability database"),
            Self::TruncatedHeader => write!(f, "header is truncated"),
            Self::InvalidHeaderLine { line } => write!(f, "header line {line} is incomplete"),
            Self::InvalidNumber { line, token } => {
                write!(f, "header line {line} has invalid number '{token}'")
            }
            Self::UnsupportedLayout { message } => write!(f, "{message}"),
            Self::InvalidOrbit { message } => write!(f, "invalid orbit sample: {message}"),
            Self::TruncatedPayload { needed, available } => {
                write!(f, "payload needs {needed} bytes but has {available}")
            }
            Self::LayerOutOfRange { layer } => write!(f, "altitude layer {layer} is out of range"),
            Self::IndexOutOfRange { name, index, limit } => {
                write!(f, "{name} index {index} is outside 0..{limit}")
            }
            Self::UnexpectedLayerLength {
                layer,
                expected,
                actual,
            } => write!(
                f,
                "layer {layer} expanded to {actual} values instead of {expected}"
            ),
            Self::UnexpectedColumnLength {
                column,
                expected,
                actual,
            } => write!(
                f,
                "probability column {column} expanded to {actual} rows instead of {expected}"
            ),
        }
    }
}

impl std::error::Error for MasterError {}

fn parse_header(data: &[u8]) -> Result<(MasterHeader, usize), MasterError> {
    let position = data
        .windows(HEADER_MAGIC.len())
        .position(|window| window == HEADER_MAGIC)
        .ok_or(MasterError::NotMasterFile)?;
    let line_end = data[position..]
        .iter()
        .position(|byte| *byte == b'\n')
        .map(|offset| position + offset)
        .ok_or(MasterError::TruncatedHeader)?;
    let mut payload_offset = line_end + 1;
    // Official files have a 1400-byte text header. Recognize its padding
    // only when all remaining bytes up to that boundary are spaces/tabs.
    if payload_offset < 1400
        && data.len() >= 1400
        && data[payload_offset..1400]
            .iter()
            .all(|byte| matches!(byte, b' ' | b'\t'))
    {
        payload_offset = 1400;
    }
    if payload_offset >= data.len() {
        return Err(MasterError::TruncatedHeader);
    }

    let text = String::from_utf8_lossy(&data[..line_end]);
    let mut lines: Vec<Vec<String>> = Vec::new();
    for raw in text.split('\n') {
        let line = raw.trim_end_matches('\r').trim();
        if line.is_empty() || line.starts_with('*') {
            continue;
        }
        let content = line.split('#').next().unwrap_or("");
        let tokens: Vec<String> = content.split_whitespace().map(str::to_string).collect();
        if !tokens.is_empty() {
            lines.push(tokens);
        }
    }

    if lines.len() < 17 {
        return Err(MasterError::TruncatedHeader);
    }

    let ints = |index: usize| -> Result<Vec<i64>, MasterError> { integer_row(&lines, index) };
    let floats = |index: usize| -> Result<Vec<f64>, MasterError> { float_row(&lines, index) };

    let version = ints(0)?;
    let ids = ints(1)?;
    if version.is_empty() || ids.len() < 3 {
        return Err(MasterError::InvalidHeaderLine { line: 1 });
    }
    let objects = &lines[5];
    let mass = floats(6)?;
    let shape = &lines[7];
    if objects.len() < 2 || mass.len() < 2 || shape.len() < 2 {
        return Err(MasterError::InvalidHeaderLine { line: 6 });
    }
    let altitude = grid_from(&floats(8)?, 8)?;
    let declination = grid_from(&floats(9)?, 9)?;
    let right_ascension = grid_from(&floats(10)?, 10)?;

    let mut bins = [MasterBin {
        min: 0.0,
        max: 0.0,
        log: false,
        cells: 0,
    }; 5];
    for (slot, line) in bins.iter_mut().zip(11..16) {
        let values = floats(line)?;
        if values.len() < 4 {
            return Err(MasterError::InvalidHeaderLine { line: line + 1 });
        }
        let cells: u32 = integer_token(&lines[line][3], line + 1)?;
        let logarithmic: u8 = integer_token(&lines[line][2], line + 1)?;
        if values[1] <= values[0] || logarithmic > 1 || cells == 0 {
            return Err(MasterError::InvalidHeaderLine { line: line + 1 });
        }
        *slot = MasterBin {
            min: values[0],
            max: values[1],
            log: logarithmic != 0,
            cells: cells as usize,
        };
    }

    let probability = &lines[16];
    if probability.is_empty() {
        return Err(MasterError::InvalidHeaderLine { line: 17 });
    }

    let dimensions: usize = integer_token(&shape[0], 8)?;
    let diameter_classes: usize = integer_token(&shape[1], 8)?;
    if dimensions == 0
        || diameter_classes == 0
        || version[0] < 0
        || ids.iter().any(|value| *value < 0)
    {
        return Err(MasterError::InvalidHeaderLine { line: 6 });
    }
    let header = MasterHeader {
        file_version: version[0],
        source_id: ids[0],
        control_volume_id: ids[1],
        control_volume_count: ids[2],
        population_source: lines[4].first().cloned().unwrap_or_default(),
        objects_total: integer_token(&objects[0], 6)?,
        objects_in_volume: integer_token(&objects[1], 6)?,
        diameter_to_mass: (mass[0], mass[1]),
        dimensions,
        diameter_classes,
        altitude_km: altitude,
        declination_deg: declination,
        right_ascension_deg: right_ascension,
        bins,
        probability_rows: integer_token(&probability[0], 17)?,
    };
    Ok((header, payload_offset))
}

fn float_row(lines: &[Vec<String>], index: usize) -> Result<Vec<f64>, MasterError> {
    let line = lines
        .get(index)
        .ok_or(MasterError::InvalidHeaderLine { line: index + 1 })?;
    line.iter()
        .map(|token| {
            token
                .parse::<f64>()
                .ok()
                .filter(|value| value.is_finite())
                .ok_or_else(|| MasterError::InvalidNumber {
                    line: index + 1,
                    token: token.clone(),
                })
        })
        .collect()
}

fn integer_row(lines: &[Vec<String>], index: usize) -> Result<Vec<i64>, MasterError> {
    lines[index]
        .iter()
        .map(|token| integer_token(token, index + 1))
        .collect()
}

/// Parse decimal/scientific integer tokens without a lossy float intermediate.
fn integer_token<T: TryFrom<i128>>(token: &str, line: usize) -> Result<T, MasterError> {
    exact_decimal_integer(token)
        .and_then(|value| T::try_from(value).ok())
        .ok_or_else(|| MasterError::InvalidNumber {
            line,
            token: token.to_string(),
        })
}

fn exact_decimal_integer(token: &str) -> Option<i128> {
    let (mantissa, exponent) = match token.split_once(['e', 'E']) {
        Some((m, e)) => (m, e.parse::<i32>().ok()?),
        None => (token, 0),
    };
    let negative = mantissa.starts_with('-');
    let mantissa = mantissa.strip_prefix(['+', '-']).unwrap_or(mantissa);
    let mut digits = String::new();
    let mut fractional = 0i32;
    let mut dot = false;
    for byte in mantissa.bytes() {
        if byte == b'.' && !dot {
            dot = true;
        } else if byte.is_ascii_digit() {
            digits.push(char::from(byte));
            if dot {
                fractional = fractional.checked_add(1)?;
            }
        } else {
            return None;
        }
    }
    if digits.is_empty() {
        return None;
    }
    if digits.bytes().all(|byte| byte == b'0') {
        return Some(0);
    }
    let mut scale = exponent.checked_sub(fractional)?;
    while scale < 0 && digits.ends_with('0') {
        digits.pop();
        scale += 1;
    }
    if !(0..=38).contains(&scale) {
        return None;
    }
    let mut value = digits.trim_start_matches('0').parse::<i128>().ok()?;
    for _ in 0..scale {
        value = value.checked_mul(10)?;
    }
    if negative {
        value.checked_neg()
    } else {
        Some(value)
    }
}

fn valid_count(value: f64, exclusive_max: f64) -> bool {
    value.is_finite() && value >= 0.0 && value < exclusive_max && value.fract() == 0.0
}

fn grid_from(values: &[f64], line: usize) -> Result<MasterGrid, MasterError> {
    if values.len() < 3 {
        return Err(MasterError::InvalidHeaderLine { line: line + 1 });
    }
    let (min, max, step) = (values[0], values[1], values[2]);
    let cell_count = ((max - min) / step).round();
    if step <= 0.0 || max <= min || cell_count < 1.0 || !valid_count(cell_count, usize::MAX as f64)
    {
        return Err(MasterError::InvalidNumber {
            line: line + 1,
            token: "invalid grid bounds or step".to_string(),
        });
    }
    let cells = cell_count as usize;
    Ok(MasterGrid {
        min,
        max,
        step,
        cells,
    })
}

fn array_block(starts: &[u32], index: usize) -> Result<usize, MasterError> {
    let start = starts
        .get(index)
        .copied()
        .ok_or(MasterError::TruncatedPayload {
            needed: index,
            available: starts.len(),
        })?;
    let start = start as usize;
    start
        .checked_sub(BLOCK_SHIFT)
        .ok_or(MasterError::TruncatedPayload {
            needed: start,
            available: BLOCK_SHIFT,
        })
}

fn read_array(
    buffer: &[u8],
    block: usize,
    width: usize,
    count: usize,
) -> Result<Vec<u32>, MasterError> {
    let overflow = || MasterError::InvalidData {
        message: "block range arithmetic overflow",
    };
    let blocks = count.checked_mul(width).ok_or_else(overflow)?.div_ceil(80);
    let start = block.checked_mul(RECORD_BYTES).ok_or_else(overflow)?;
    let end = start
        .checked_add(blocks.checked_mul(RECORD_BYTES).ok_or_else(overflow)?)
        .ok_or_else(overflow)?;
    if end > buffer.len() {
        return Err(MasterError::TruncatedPayload {
            needed: end,
            available: buffer.len(),
        });
    }
    let mut reader = BitReader::new(&buffer[start..end]);
    let mut values = Vec::with_capacity(count);
    for _ in 0..count {
        values.push(reader.read(width)?);
    }
    Ok(values)
}

struct BitReader<'a> {
    buffer: &'a [u8],
    position: usize,
}

impl<'a> BitReader<'a> {
    fn new(buffer: &'a [u8]) -> Self {
        Self {
            buffer,
            position: 0,
        }
    }

    /// LSB-first bit stream: bit i is bit (i % 8) of byte (i / 8).
    fn read(&mut self, width: usize) -> Result<u32, MasterError> {
        if width == 0 || width > 31 {
            return Err(MasterError::UnsupportedLayout {
                message: "bit width must be in 1..=31",
            });
        }
        let byte = self.position / 8;
        let shift = self.position % 8;
        let bytes = (shift + width).div_ceil(8);
        if byte + bytes > self.buffer.len() {
            return Err(MasterError::TruncatedPayload {
                needed: byte + bytes,
                available: self.buffer.len(),
            });
        }
        let mut chunk: u64 = 0;
        for offset in 0..bytes {
            chunk |= (self.buffer[byte + offset] as u64) << (8 * offset);
        }
        self.position += width;
        Ok(((chunk >> shift) & ((1u64 << width) - 1)) as u32)
    }
}

/// Split the two cross-reference words into the five 1-based grid indices.
///
/// Port of MASTER's `kprbrv_` (mode 1 for `kprb1`, mode 2 for `kprb2`). The
/// all-zero pair is the empty row and carries no index.
fn split_kprb(v1: u32, v2: u32, n1: u32, n3: u32, n5: u32) -> PopulationIndices {
    if v1 == 0 && v2 == 0 || n1 == 0 || n3 == 0 || n5 == 0 {
        return PopulationIndices::default();
    }
    let a = v1 - 1;
    let b = v2 - 1;
    let q = b / n3;
    PopulationIndices {
        perigee: a % n1 + 1,
        eccentricity: a / n1 + 1,
        inclination: b % n3 + 1,
        diameter: q / n5 + 1,
        aop: q % n5 + 1,
    }
}

/// `int2flt` from MASTER: `(r / 1e6) * 10^(q - 14)`.
fn int2flt(code: u32) -> f64 {
    let q = (code / BIT_MILLION) as i32;
    let remainder = code % BIT_MILLION;
    (f64::from(remainder) / f64::from(BIT_MILLION)) * pow_int(10.0, q - 14)
}

/// Binary exponentiation in the operation order used by MASTER.
fn pow_int(base: f64, exponent: i32) -> f64 {
    let mut result = base;
    let mut power = exponent.unsigned_abs();
    if power & 1 == 0 {
        result = 1.0;
    }
    let mut square = base;
    loop {
        power >>= 1;
        if power == 0 {
            break;
        }
        loop {
            square *= square;
            if power & 1 == 0 {
                break;
            }
            result *= square;
            power >>= 1;
            if power == 0 {
                return if exponent < 0 { 1.0 / result } else { result };
            }
        }
    }
    if exponent < 0 {
        1.0 / result
    } else {
        result
    }
}

/// Map a value to a 1-based cell using MASTER's `min + (i-1)*step` grid.
fn grid_index(bin: &MasterBin, value: f64) -> Option<u32> {
    if !value.is_finite() {
        return None;
    }
    let scaled = if bin.log {
        if value <= 0.0 {
            return None;
        }
        value.log10()
    } else {
        value
    };
    if scaled < bin.min || scaled >= bin.max {
        return None;
    }
    Some(scale_index(scaled, bin.min, bin.max, bin.cells))
}

fn scale_index(value: f64, min: f64, max: f64, cells: usize) -> u32 {
    let index = ((value - min) * cells as f64 / (max - min)).floor() as u32 + 1;
    index.min(cells as u32)
}

/// Sub-bin of `diameter_m` inside a diameter class spanning `[lower, upper)`.
///
/// The upper edge has to be **inclusive** here. [`MasterPopulation::diameter_class`]
/// selects the class with `threshold <= diameter`, but a diameter sitting on a
/// class edge can share its `log10` with that edge: the population stores the
/// edge as `0.010000000000000002`, and `log10` of it and of `0.01` are both
/// `-2.0`. A strict upper bound then rejected values the class selection had
/// just accepted, so `rows_for_orbit` failed with "diameter is outside its class
/// bounds" for `0.01 m`. Treating the edge as the top sub-bin is also what
/// `scale_index` produces before its clamp: `cells + 1`.
fn sub_index(min: f64, lower: f64, upper: f64, cells: usize, diameter_m: f64) -> Option<u32> {
    if !(diameter_m.is_finite() && diameter_m > 0.0) {
        return None;
    }
    let lo = lower.log10().max(min);
    let hi = upper.log10();
    // A zero-width or inverted class cannot hold a sub-bin; the comparisons are
    // written so that NaN bounds also fall through to `None`.
    if hi <= lo {
        return None;
    }
    let value = diameter_m.log10();
    if value < lo || value > hi {
        return None;
    }
    Some(scale_index(value, lo, hi, cells))
}

fn near(a: u32, b: u32, tolerance: u32) -> bool {
    a.abs_diff(b) <= tolerance
}

/// Expand 25-bit codes, treating `q >= 32` as a run-length repeat.
fn expand(codes: &[u32], expected: usize) -> Result<Vec<f64>, MasterError> {
    let mut values = Vec::new();
    let mut previous = None;
    for code in codes {
        let repeat = if code / BIT_MILLION >= 32 {
            if previous.is_none() {
                return Err(MasterError::InvalidData {
                    message: "leading RLE marker",
                });
            }
            (code % BIT_MILLION) as usize
        } else {
            previous = Some(int2flt(*code));
            1
        };
        if repeat > expected.saturating_sub(values.len()) {
            return Err(MasterError::InvalidData {
                message: "RLE expansion exceeds expected length",
            });
        }
        values.extend(std::iter::repeat_n(previous.unwrap(), repeat));
    }
    if values.len() != expected {
        return Err(MasterError::InvalidData {
            message: "RLE expansion has incorrect length",
        });
    }
    Ok(values)
}
