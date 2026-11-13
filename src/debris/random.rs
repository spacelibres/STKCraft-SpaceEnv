//! Three-LCG, 97-slot uniform generator for the supported meteoroid helper.
//!
//! The state recurrences are:
//! ```text
//! x1 = (7141 * x1 + 54773) mod 259200
//! x2 = (8121 * x2 + 28411) mod 134456
//! x3 = (4561 * x3 + 51349) mod 243000
//! ```
//! A draw updates the states, selects a shuffle-table entry and replaces it.
//! This is not Marsaglia-Zaman RANMAR. Distribution transforms, application-level
//! reseeding and complete simulation scheduling are outside this helper.

/// The three-LCG / 97-slot raw-uniform core used by MASTER's `randes_`.
#[derive(Debug, Clone)]
pub struct MasterUniformRng {
    x1: u32,
    x2: u32,
    x3: u32,
    table: [f64; 97],
}

/// Historical alias retained for source compatibility; the family name was incorrect.
#[deprecated(
    since = "0.1.13",
    note = "Use MasterUniformRng; this algorithm is not RANMAR"
)]
pub type Ranmar = MasterUniformRng;

impl MasterUniformRng {
    /// Seed used by the official meteoroid runs.
    pub const MASTER_SEED: i32 = -1;

    /// Create the raw-uniform helper with an explicit seed.
    ///
    /// Native initialization has been compared for seed `-1`. Other seeds are
    /// this helper's deterministic policy, not the native mode-selector API.
    pub fn new(seed: i32) -> Self {
        let mut x1 = (54_773i64 - i64::from(seed)).rem_euclid(259_200) as u32;
        x1 = ((7141 * i64::from(x1) + 54_773) % 259_200) as u32;
        let mut x2 = x1 % 134_456;
        let x3 = x1 % 243_000;
        let mut table = [0.0f64; 97];
        for slot in &mut table {
            x1 = ((7141 * i64::from(x1) + 54_773) % 259_200) as u32;
            x2 = ((8121 * i64::from(x2) + 28_411) % 134_456) as u32;
            *slot = (f64::from(x1) + f64::from(x2) / 134_456.0) / 259_200.0;
        }
        Self { x1, x2, x3, table }
    }

    /// Create the generator with MASTER's default seed.
    pub fn master() -> Self {
        Self::new(Self::MASTER_SEED)
    }

    /// Next raw draw in `[0, 1)`.
    pub fn next_uniform(&mut self) -> f64 {
        loop {
            self.x1 = ((7141 * u64::from(self.x1) + 54_773) % 259_200) as u32;
            self.x2 = ((8121 * u64::from(self.x2) + 28_411) % 134_456) as u32;
            self.x3 = ((4561 * u64::from(self.x3) + 51_349) % 243_000) as u32;
            let index = 1 + (97 * u64::from(self.x3)) / 243_000;
            if (1..=97).contains(&index) {
                let slot = index as usize - 1;
                let value = self.table[slot];
                self.table[slot] =
                    (f64::from(self.x1) + f64::from(self.x2) / 134_456.0) / 259_200.0;
                return value;
            }
        }
    }
}
