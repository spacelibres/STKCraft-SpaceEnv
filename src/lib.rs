//! Space environment data and models.
//!
//! Independent models include neutral atmospheres, magnetic fields, solar
//! visibility, direct and planetary irradiance, historical trapped-particle
//! flux, and parameterized electron layers. Activity and particle-data readers
//! are separate from model-specific evaluation.
//! Parsing consumes caller-supplied data; environment evaluation never reads
//! files, fetches network resources, or owns a scenario or propagator.

pub mod atmosphere;
pub mod debris;
pub mod eclipse;
pub mod flux;
pub mod ionosphere;
pub mod irradiance;
pub mod magnetic;
pub mod radiation;
pub mod time;
