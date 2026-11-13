//! Space debris and meteoroid environment data.
//!
//! This module reads the MASTER population container, official flux spectra
//! and the optional CPE event dump. It provides the spatial-density cube, the
//! control-volume cell index, probability tables, event-density diagnostics and
//! spectrum lookup. [`CpmBackground`] adds validated SI cell/group queries and
//! [`GruenBackground`] the existing spherical-target integral-flux convention;
//! these do not generate a complete flux spectrum from an orbit. Orbit
//! geometry and time are supplied by the neighbouring libraries:
//! `stkcraft-geocalc` for geometry and `stkcraft-time` for civil dates. The
//! MASTER data files themselves are licensed by ESA and are not part of this
//! repository.

mod cpe;
mod master;
mod meteoroid;
mod random;
mod spectrum;
mod track;
mod volume;

pub use cpe::{CpeError, MasterCpe, MasterCpeEvent, MasterCpeHeader};
pub use master::{
    DensityPrecision, MasterBin, MasterError, MasterGrid, MasterHeader, MasterOrbitSample,
    MasterPopulation, MatchedProbabilityRow, PopulationEpoch, PopulationIndices, ProbabilityColumn,
    ProbabilityRow,
};
pub use meteoroid::{
    cell_for_direction, diameter_m_from_mass_kg, fold_direction, gruen_flux, gruen_mass_borders,
    mass_kg_from_diameter_m, populations_from_switches, stream_diameter_spectrum,
    stream_diameter_spectrum_sum, AnnualStream, CpmDatabase, CpmShell, MassCdf, MassPopulation,
    MassWindow, MeteoroidCell, MeteoroidError, MeteoroidHeader, MeteoroidParticle, StreamActivity,
    StreamModel, StreamTable, CPM_BIN_WIDTH_DEG, CPM_MASS_CLASSES, CPM_SPACE_CELLS,
    CPM_TOP_MASS_LOG10_KG, CPM_UNIT_BYTES, GRUEN_TOP_MASS_LOG10_KG, MASS_GRID_STEP_DECADES,
    METEROID_POPULATIONS, OBLIQUITY_DEG, POPULATION_SWITCH_ORDER, STREAM_MASS_RANGE_LOG10_KG,
};
#[allow(deprecated)]
pub use random::{MasterUniformRng, Ranmar};
pub use spectrum::{
    diameter_bin_100, event_flux_per_m2_year, MasterSpectrum, SpectrumBin, SpectrumError,
    DIAMETER_BINS, DIAMETER_BIN_WIDTH_DECADES, DIAMETER_MIN_M, EVENT_FLUX_FACTOR,
};
pub use track::{
    arc_cells, crossings, j2_secular_rates, ArcCell, TrackAxis, TrackCrossing, TrackPosition,
    TrackSample, J2_RATE_EARTH_RADIUS_KM, J2_RATE_REFERENCE, TRACK_SAMPLES, TRACK_STEP_DEG,
};
pub use volume::{ControlVolume, ControlVolumeCell};

mod background;
pub use background::{
    CpmBackground, CpmBackgroundCell, CpmBackgroundGroup, GruenBackground, MeteoroidLocation,
};
