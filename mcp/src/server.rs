use crate::inputs::Inputs;
use rmcp::{
    handler::server::{router::tool::ToolRouter, wrapper::Parameters},
    model::{CallToolResult, Implementation, ServerCapabilities, ServerConfig},
    schemars, tool, tool_handler, tool_router, ServerHandler,
};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use spaceenv::{
    atmosphere::{nrlmsise00, us1976, Nrlmsise00Activity, Nrlmsise00Ap, Nrlmsise00Input},
    ionosphere::ChapmanAlpha,
    magnetic::{
        trace_field_line, Geodetic, GsmFrame, MagneticModel, Shue1998, T96Input, TraceConfig,
        TraceDirection, TraceStop, T96,
    },
    radiation::{DifferentialFlux, IntegralFlux},
};
use std::sync::Arc;

#[derive(Debug, Deserialize, Serialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MagneticRequest {
    /// ID registered with --cof; inspect capabilities first.
    coefficient_id: String,
    /// UTC decimal year, within the registered coefficient validity.
    decimal_year: f64,
    /// WGS84 geodetic north latitude in degrees.
    latitude_deg: f64,
    /// East longitude in degrees; the library wraps longitude.
    longitude_deg: f64,
    /// WGS84 ellipsoidal height, kilometres; coefficient height limits apply.
    height_km: f64,
}

#[derive(Debug, Deserialize, Serialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TraceRequest {
    coefficient_id: String,
    decimal_year: f64,
    /// Geocentric Earth-fixed Cartesian seed in metres, outside WGS84 equatorial radius.
    seed_ecef_m: [f64; 3],
    direction: Direction,
    /// Spherical integration stop; must be >= 6378137 m for the exterior field API.
    inner_radius_m: f64,
    outer_radius_m: f64,
    initial_step_m: f64,
    min_step_m: f64,
    max_step_m: f64,
    /// Local RK4 step-doubling error tolerance, NOT a global accuracy bound.
    absolute_tolerance_m: f64,
    max_arc_length_m: f64,
    /// Maximum attempted steps including rejected steps, 1..2048.
    max_steps: usize,
    /// Optional native T96 coupling; omission retains the internal-only calculation.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    external_t96: Option<T96Coupling>,
}

#[derive(Debug, Deserialize, Serialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct T96Request {
    dynamic_pressure_npa: f64,
    dst_nt: f64,
    imf_by_gsm_nt: f64,
    imf_bz_gsm_nt: f64,
    dipole_tilt_rad: f64,
    /// GSM Cartesian position in Earth radii, Re=6371.2 km; 1 < r < 60 Re.
    position_gsm_re: [f64; 3],
}

#[derive(Debug, Deserialize, Serialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct T96Coupling {
    /// Caller-supplied same-state Earth-fixed Sun direction, not an ephemeris.
    sun_direction_ecef: [f64; 3],
    dynamic_pressure_npa: f64,
    dst_nt: f64,
    imf_by_gsm_nt: f64,
    imf_bz_gsm_nt: f64,
}

#[derive(Debug, Deserialize, Serialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MagnetosphereRequest {
    coefficient_id: String,
    decimal_year: f64,
    position_ecef_m: [f64; 3],
    external_t96: T96Coupling,
}

fn prepare_external(
    model: &MagneticModel,
    year: f64,
    drivers: &T96Coupling,
) -> Result<(GsmFrame, T96), String> {
    let north = model
        .centered_dipole(year)
        .map_err(|e| e.to_string())?
        .north_axis_ecef();
    let frame = GsmFrame::new(drivers.sun_direction_ecef, north)
        .map_err(|_| "Sun direction and coefficient dipole cannot define GSM".to_owned())?;
    let external = T96::new(T96Input {
        dynamic_pressure_npa: drivers.dynamic_pressure_npa,
        dst_nt: drivers.dst_nt,
        imf_by_gsm_nt: drivers.imf_by_gsm_nt,
        imf_bz_gsm_nt: drivers.imf_bz_gsm_nt,
        dipole_tilt_rad: frame.dipole_tilt_rad(),
    })
    .map_err(|e| e.to_string())?;
    Ok((frame, external))
}

#[derive(Debug, Deserialize, Serialize, schemars::JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Direction {
    Along,
    Against,
}

#[derive(Debug, Deserialize, Serialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RadiationRequest {
    /// Omit for integral flux; select differential for the fixed +/-0.001 MeV stencil.
    #[serde(default)]
    differential: bool,
    /// ID registered with a model-specific --ae8min/--ae8max/--ap8min/--ap8max flag.
    map_id: String,
    /// Native historical model L, NOT radius in Earth radii or a modern L estimate.
    native_l: f64,
    /// Native historical B/B0, NOT modern B/Bmin.
    native_b_over_b0: f64,
    /// 1..256 explicit MeV thresholds, within the actual quantized map energy range.
    energies_mev: Vec<f64>,
}

#[derive(Debug, Deserialize, Serialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BoundaryRequest {
    dynamic_pressure_npa: f64,
    imf_bz_gsm_nt: f64,
    /// Polar angles from the caller's upstream axis, radians; 1..256 samples.
    theta_rad: Vec<f64>,
}

#[derive(Debug, Deserialize, Serialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AtmosphereRequest {
    /// Geometric altitude in metres, 0..70000.
    altitude_m: f64,
}

#[derive(Debug, Deserialize, Serialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MsisRequest {
    day_of_year: u16,
    utc_seconds: f64,
    altitude_m: f64,
    latitude_rad: f64,
    longitude_rad: f64,
    /// Caller-supplied apparent local solar time, hours; not derived from mean longitude.
    local_apparent_solar_time_hours: f64,
    /// Previous UTC day's observed flux at actual Sun-Earth distance, sfu.
    daily_f107_sfu: f64,
    /// Centred 81-day mean observed flux at actual Sun-Earth distance, sfu.
    mean81_f107_sfu: f64,
    ap: ApInput,
}

#[derive(Debug, Deserialize, Serialize, schemars::JsonSchema)]
#[serde(
    tag = "mode",
    content = "value",
    rename_all = "snake_case",
    deny_unknown_fields
)]
pub enum ApInput {
    Daily(f64),
    /// daily, current, -3/-6/-9 h, means -12..-33 h and -36..-57 h.
    History([f64; 7]),
}

#[derive(Debug, Deserialize, Serialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ChapmanRequest {
    peak_density_m3: f64,
    peak_height_m: f64,
    scale_height_m: f64,
    altitude_m: f64,
    lower_height_m: f64,
    upper_height_m: f64,
}

#[derive(Clone)]
pub struct SpaceEnvServer {
    inputs: Arc<Inputs>,
    tool_router: ToolRouter<Self>,
}

fn failure(code: &str, message: impl ToString) -> CallToolResult {
    CallToolResult::structured_error(
        json!({"status": "error", "code": code, "message": message.to_string()}),
    )
}

fn success(mut value: Value) -> CallToolResult {
    value["status"] = json!("ok");
    value["library_version"] = json!(env!("CARGO_PKG_VERSION"));
    CallToolResult::structured(value)
}

impl SpaceEnvServer {
    pub fn new(inputs: Inputs) -> Self {
        Self {
            inputs: Arc::new(inputs),
            tool_router: Self::tool_router(),
        }
    }
}

#[tool_router]
impl SpaceEnvServer {
    #[tool(
        description = "List actual native Rust capabilities, registered input identities and unimplemented models. No data downloads.",
        annotations(
            read_only_hint = true,
            destructive_hint = false,
            idempotent_hint = true,
            open_world_hint = false
        )
    )]
    fn spaceenv_capabilities(&self) -> CallToolResult {
        success(json!({
            "runtime": "native Rust library, standalone Rust MCP adapter",
            "coefficient_inputs": self.inputs.magnetic.values().map(|x| &x.identity).collect::<Vec<_>>(),
            "radiation_inputs": self.inputs.radiation.values().map(|x| &x.identity).collect::<Vec<_>>(),
            "available_tools": ["spaceenv_capabilities", "spaceenv_workflow", "spaceenv_t96_field", "spaceenv_magnetosphere_field", "spaceenv_magnetic_field", "spaceenv_magnetic_trace", "spaceenv_radiation_spectrum", "spaceenv_magnetopause", "spaceenv_us1976", "spaceenv_nrlmsise00", "spaceenv_chapman"],
            "not_implemented": ["geographic AE8/AP8 mapping", "OMNI/GOES scientific readers", "OP2010 precipitation", "GLOW emission"],
            "data_policy": "Only inputs explicitly registered at startup; IDs are not file paths. No network or file writes.",
            "limits": {"spectrum_thresholds":256, "boundary_angles":256, "trace_attempted_steps":2048}
        }))
    }

    #[tool(
        description = "Read the bundled SpaceEnv skill for tool selection, explicit inputs, units, missing values and scientific interpretation.",
        annotations(
            read_only_hint = true,
            destructive_hint = false,
            idempotent_hint = true,
            open_world_hint = false
        )
    )]
    fn spaceenv_workflow(&self) -> CallToolResult {
        success(
            json!({"skill_name":"spacelibre-spaceenv", "skill_markdown":include_str!("../../skills/spacelibre-spaceenv/SKILL.md"), "connection_markdown":include_str!("../../skills/spacelibre-spaceenv/references/CONNECTION.md")}),
        )
    }

    #[tool(
        description = "Evaluate native T96 external-only GSM field in nT at a GSM position in Re=6371.2 km with explicit pressure, Dst, IMF By/Bz and tilt. No internal field, time inference or observations.",
        annotations(
            read_only_hint = true,
            destructive_hint = false,
            idempotent_hint = true,
            open_world_hint = false
        )
    )]
    fn spaceenv_t96_field(&self, Parameters(p): Parameters<T96Request>) -> CallToolResult {
        let request = json!(&p);
        let model = match T96::new(T96Input {
            dynamic_pressure_npa: p.dynamic_pressure_npa,
            dst_nt: p.dst_nt,
            imf_by_gsm_nt: p.imf_by_gsm_nt,
            imf_bz_gsm_nt: p.imf_bz_gsm_nt,
            dipole_tilt_rad: p.dipole_tilt_rad,
        }) {
            Ok(m) => m,
            Err(e) => return failure("model_domain", e),
        };
        match model.field_gsm_nt(p.position_gsm_re) {
            Ok(field) => success(
                json!({"model":"T96_1996","model_kind":"external_only","frame":"GSM","field_nt":field,"position_unit":"Re=6371.2 km","field_unit":"nT","request":request,
                "interpretation":"Instantaneous empirical model; finite domain is not a calibration or observational accuracy guarantee. Exterior behavior retains historical reference-dipole subtraction."}),
            ),
            Err(e) => failure("model_domain", e),
        }
    }

    #[tool(
        description = "Combine native IGRF/WMM and T96 at an ECEF position in metres. Derive GSM north/tilt from the same coefficient year and explicit same-state Sun direction. Return separate internal/external/total ECEF fields in tesla; no ephemeris or default activity.",
        annotations(
            read_only_hint = true,
            destructive_hint = false,
            idempotent_hint = true,
            open_world_hint = false
        )
    )]
    fn spaceenv_magnetosphere_field(
        &self,
        Parameters(p): Parameters<MagnetosphereRequest>,
    ) -> CallToolResult {
        let Some(input) = self.inputs.magnetic.get(&p.coefficient_id) else {
            return failure(
                "missing_input",
                "unknown coefficient_id; inspect capabilities",
            );
        };
        let (frame, external) =
            match prepare_external(&input.model, p.decimal_year, &p.external_t96) {
                Ok(s) => s,
                Err(e) => return failure("model_domain", e),
            };
        match input
            .model
            .with_external_field_ecef(p.decimal_year, p.position_ecef_m, &frame, |g| {
                external.field_gsm_nt(g)
            }) {
            Ok(b) => success(
                json!({"input":input.identity,"request":p,"model_kind":"internal_plus_native_t96","frame":"ECEF","field_unit":"T",
                "internal_ecef_t":b.internal_ecef_t,"external_ecef_t":b.external_ecef_t,"total_ecef_t":b.total_ecef_t,
                "gsm_axes_ecef":frame.axes_ecef(),"dipole_tilt_rad":frame.dipole_tilt_rad(),
                "interpretation":"Explicit fixed-state model composition, not observed global field. T96 exterior reference-dipole subtraction does not exactly cancel a modern IGRF field."}),
            ),
            Err(e) => failure("model_domain", format!("{e:?}")),
        }
    }

    #[tool(
        description = "Evaluate native IGRF/WMM internal field in geodetic NED. Requires a registered COF ID. This does not include external currents or T96.",
        annotations(
            read_only_hint = true,
            destructive_hint = false,
            idempotent_hint = true,
            open_world_hint = false
        )
    )]
    fn spaceenv_magnetic_field(
        &self,
        Parameters(p): Parameters<MagneticRequest>,
    ) -> CallToolResult {
        let Some(input) = self.inputs.magnetic.get(&p.coefficient_id) else {
            return failure(
                "missing_input",
                "unknown coefficient_id; inspect capabilities",
            );
        };
        match input.model.evaluate(
            p.decimal_year,
            Geodetic::new(p.latitude_deg, p.longitude_deg, p.height_km),
        ) {
            Ok(f) => success(
                json!({"model_kind":"internal_only", "input":input.identity, "decimal_year":p.decimal_year,
                "position":{"latitude_deg":p.latitude_deg,"longitude_deg":p.longitude_deg,"height_km":p.height_km,"ellipsoid":"WGS84"},
                "frame":"geodetic NED", "field_t":[f.north_t,f.east_t,f.down_t],
                "field_nt":[f.north_t*1e9,f.east_t*1e9,f.down_t*1e9], "total_t":f.total_t()}),
            ),
            Err(e) => failure("model_domain", e),
        }
    }

    #[tool(
        description = "Integrate a fixed-state IGRF/WMM field line in ECEF metres, optionally coupled to native T96 with explicit solar direction/drivers. Returns stop reason and samples; not a particle trajectory.",
        annotations(
            read_only_hint = true,
            destructive_hint = false,
            idempotent_hint = true,
            open_world_hint = false
        )
    )]
    fn spaceenv_magnetic_trace(&self, Parameters(p): Parameters<TraceRequest>) -> CallToolResult {
        let Some(input) = self.inputs.magnetic.get(&p.coefficient_id) else {
            return failure(
                "missing_input",
                "unknown coefficient_id; inspect capabilities",
            );
        };
        if p.max_steps == 0
            || p.max_steps > 2048
            || p.inner_radius_m < 6_378_137.0
            || p.max_arc_length_m > 1e9
        {
            return failure(
                "request_limit",
                "require 1..2048 steps, inner_radius_m >= 6378137 and max_arc_length_m <= 1e9",
            );
        }
        let external_state = match &p.external_t96 {
            Some(drivers) => {
                if p.outer_radius_m + p.max_step_m >= 60.0 * 6_371_200.0 {
                    return failure("request_limit", "coupled trace outer radius plus max step must remain below 60 T96 Earth radii");
                }
                match prepare_external(&input.model, p.decimal_year, drivers) {
                    Ok(state) => Some(state),
                    Err(e) => return failure("model_domain", e),
                }
            }
            None => None,
        };
        let model_kind = if external_state.is_some() {
            "internal_plus_native_t96"
        } else {
            "internal_only_exterior_continuation"
        };
        let request = json!(&p);
        let config = TraceConfig {
            inner_radius_m: p.inner_radius_m,
            outer_radius_m: p.outer_radius_m,
            initial_step_m: p.initial_step_m,
            min_step_m: p.min_step_m,
            max_step_m: p.max_step_m,
            absolute_tolerance_m: p.absolute_tolerance_m,
            max_arc_length_m: p.max_arc_length_m,
            max_steps: p.max_steps,
        };
        let direction = match p.direction {
            Direction::Along => TraceDirection::Along,
            Direction::Against => TraceDirection::Against,
        };
        match trace_field_line(p.seed_ecef_m, direction, config, |position| {
            if let Some((frame, external)) = &external_state {
                input
                    .model
                    .with_external_field_ecef(p.decimal_year, position, frame, |g| {
                        external.field_gsm_nt(g)
                    })
                    .map(|b| b.total_ecef_t)
                    .map_err(|e| format!("{e:?}"))
            } else {
                input
                    .model
                    .internal_field_ecef(p.decimal_year, position)
                    .map_err(|e| e.to_string())
            }
        }) {
            Ok(line) => {
                let stop = match line.stop {
                    TraceStop::InnerRadius => "inner_radius",
                    TraceStop::OuterRadius => "outer_radius",
                    TraceStop::ArcLength => "arc_length",
                    TraceStop::StepLimit => "step_limit",
                    TraceStop::StepUnderflow => "step_underflow",
                };
                let samples:Vec<_> = line.samples.iter().map(|s|json!({"position_ecef_m":s.position_m,"field_ecef_t":s.field_t,"arc_length_m":s.arc_length_m})).collect();
                success(
                    json!({"input":input.identity,"decimal_year":p.decimal_year,"model_kind":model_kind,
                    "request":request,"frame":"ECEF","direction":format!("{direction:?}"),"stop":stop,"samples":samples,
                    "interpretation":"Fixed-state field geometry; a stopping limit does not prove an open or closed field line. Local tolerance is not global accuracy."}),
                )
            }
            Err(e) => failure("trace", format!("{e:?}")),
        }
    }

    #[tool(
        description = "Evaluate native historical AE8/AP8 omnidirectional INTEGRAL flux at explicit L and B/B0 for MeV thresholds. Select differential=true for the native fixed-stencil spectrum. Not geographic conversion, dose or GOES observation.",
        annotations(
            read_only_hint = true,
            destructive_hint = false,
            idempotent_hint = true,
            open_world_hint = false
        )
    )]
    fn spaceenv_radiation_spectrum(
        &self,
        Parameters(p): Parameters<RadiationRequest>,
    ) -> CallToolResult {
        let Some(input) = self.inputs.radiation.get(&p.map_id) else {
            return failure("missing_input", "unknown map_id; inspect capabilities");
        };
        if p.energies_mev.is_empty() || p.energies_mev.len() > 256 {
            return failure("request_limit", "require 1..256 explicit energy thresholds");
        }
        let mut values = Vec::with_capacity(p.energies_mev.len());
        for energy in &p.energies_mev {
            if p.differential {
                match input.model.differential_flux(p.native_l,p.native_b_over_b0,*energy) {
                    Ok(DifferentialFlux::Available{flux_m2_s_mev})=>values.push(json!({"energy_mev":energy,"status":"available","flux_m2_s_mev":flux_m2_s_mev})),
                    Ok(DifferentialFlux::UnavailableOrBelowResolution)=>values.push(json!({"energy_mev":energy,"status":"unavailable_or_below_resolution","flux_m2_s_mev":null})),
                    Err(e)=>return failure("model_domain",e),
                }
                continue;
            }

            match input.model.integral_flux(p.native_l, p.native_b_over_b0, *energy) {
                Ok(IntegralFlux::Available {flux_m2_s, log10_flux_cm2_s})=>values.push(json!({"energy_mev":energy,"status":"available","flux_m2_s":flux_m2_s,"log10_flux_cm2_s":log10_flux_cm2_s})),
                Ok(IntegralFlux::UnavailableOrBelowResolution)=>values.push(json!({"energy_mev":energy,"status":"unavailable_or_below_resolution","flux_m2_s":null,"log10_flux_cm2_s":null})),
                Err(e)=>return failure("model_domain",e),
            }
        }
        success(
            json!({"input":input.identity,"native_l":p.native_l,"native_b_over_b0":p.native_b_over_b0,
            "quantity":if p.differential {"omnidirectional fixed-stencil differential flux"} else {"omnidirectional integral flux above threshold"}, "flux_unit":if p.differential {"m^-2 s^-1 MeV^-1"} else {"m^-2 s^-1"}, "energy_unit":"MeV", "values":values,
            "interpretation":"Historical statistical model, not a current global observation; unavailable values are not zero."}),
        )
    }

    #[tool(
        description = "Evaluate Shue 1998 statistical magnetopause radii. Inputs are nPa, upstream GSM Bz nT and angles rad; outputs use dimensionless model Earth radii. Independent of any field provider.",
        annotations(
            read_only_hint = true,
            destructive_hint = false,
            idempotent_hint = true,
            open_world_hint = false
        )
    )]
    fn spaceenv_magnetopause(&self, Parameters(p): Parameters<BoundaryRequest>) -> CallToolResult {
        if p.theta_rad.is_empty() || p.theta_rad.len() > 256 {
            return failure("request_limit", "require 1..256 angles");
        }
        let model = match Shue1998::new(p.dynamic_pressure_npa, p.imf_bz_gsm_nt) {
            Ok(x) => x,
            Err(e) => return failure("model_domain", e),
        };
        let mut radii = Vec::new();
        for theta in &p.theta_rad {
            match model.radius_re(*theta) {
                Ok(x) => radii.push(x),
                Err(e) => return failure("model_domain", e),
            }
        }
        success(
            json!({"model":"Shue1998","dynamic_pressure_npa":p.dynamic_pressure_npa,"imf_bz_gsm_nt":p.imf_bz_gsm_nt,
            "theta_rad":p.theta_rad,"radius_re":radii,"nose_re":model.nose_re(),"flaring":model.flaring(),
            "interpretation":"Statistical geometry, independent of magnetic field; caller supplies upstream orientation and physical Earth-radius convention."}),
        )
    }

    #[tool(
        description = "Evaluate native US1976 atmosphere subset at explicit geometric altitude 0..70000 m. Returns SI density, pressure and temperature; not a high-altitude space atmosphere.",
        annotations(
            read_only_hint = true,
            destructive_hint = false,
            idempotent_hint = true,
            open_world_hint = false
        )
    )]
    fn spaceenv_us1976(&self, Parameters(p): Parameters<AtmosphereRequest>) -> CallToolResult {
        match us1976(p.altitude_m) {
            Ok(s) => success(
                json!({"model":"US1976_subset","altitude_m":p.altitude_m,"density_kg_m3":s.density_kg_m3,"pressure_pa":s.pressure_pa,"temperature_k":s.temperature_k}),
            ),
            Err(e) => failure("model_domain", e),
        }
    }

    #[tool(
        description = "Evaluate native NRLMSISE00 with explicit UTC day/seconds, geodetic radians/metres, apparent solar hours, observed F10.7 and daily or historical Ap. No activity defaults or downloads.",
        annotations(
            read_only_hint = true,
            destructive_hint = false,
            idempotent_hint = true,
            open_world_hint = false
        )
    )]
    fn spaceenv_nrlmsise00(&self, Parameters(p): Parameters<MsisRequest>) -> CallToolResult {
        let explicit_input = json!(&p);
        let input = Nrlmsise00Input {
            day_of_year: p.day_of_year,
            utc_seconds: p.utc_seconds,
            altitude_m: p.altitude_m,
            latitude_rad: p.latitude_rad,
            longitude_rad: p.longitude_rad,
            local_apparent_solar_time_hours: p.local_apparent_solar_time_hours,
            activity: Nrlmsise00Activity {
                daily_f107_sfu: p.daily_f107_sfu,
                mean81_f107_sfu: p.mean81_f107_sfu,
                ap: match p.ap {
                    ApInput::Daily(v) => Nrlmsise00Ap::Daily(v),
                    ApInput::History(v) => Nrlmsise00Ap::History(v),
                },
            },
        };
        match nrlmsise00(&input) {
            Ok(s) => success(
                json!({"model":"NRLMSISE00","explicit_input":explicit_input,"density_kg_m3":s.density_kg_m3,"effective_density_kg_m3":s.effective_density_kg_m3,
                "temperature_k":s.temperature_k,"exospheric_temperature_k":s.exospheric_temperature_k,
                "species_m3":{"he":s.species.he_m3,"o":s.species.o_m3,"n2":s.species.n2_m3,"o2":s.species.o2_m3,"ar":s.species.ar_m3,"h":s.species.h_m3,"n":s.species.n_m3,"anomalous_o":s.species.anomalous_o_m3}}),
            ),
            Err(e) => failure("model_domain", e),
        }
    }

    #[tool(
        description = "Evaluate parameterized Chapman-alpha electron density and finite vertical TEC with explicit layer parameters. Not IRI, a global forecast, slant TEC or radio propagation.",
        annotations(
            read_only_hint = true,
            destructive_hint = false,
            idempotent_hint = true,
            open_world_hint = false
        )
    )]
    fn spaceenv_chapman(&self, Parameters(p): Parameters<ChapmanRequest>) -> CallToolResult {
        let model = match ChapmanAlpha::new(p.peak_density_m3, p.peak_height_m, p.scale_height_m) {
            Ok(m) => m,
            Err(e) => return failure("model_domain", e),
        };
        let density = match model.density(p.altitude_m) {
            Ok(n) => n,
            Err(e) => return failure("model_domain", e),
        };
        match model.vertical_tec(p.lower_height_m, p.upper_height_m) {
            Ok(tec) => success(
                json!({"model":"Chapman_alpha","altitude_m":p.altitude_m,"density_m3":density,"vertical_tec_m2":tec,
                "layer":{"peak_density_m3":p.peak_density_m3,"peak_height_m":p.peak_height_m,"scale_height_m":p.scale_height_m},"integration_bounds_m":[p.lower_height_m,p.upper_height_m]}),
            ),
            Err(e) => failure("model_domain", e),
        }
    }
}

#[tool_handler(router = self.tool_router)]
impl ServerHandler for SpaceEnvServer {
    fn get_info(&self) -> ServerConfig {
        ServerConfig::new(ServerCapabilities::builder().enable_tools().build())
            .with_server_info(Implementation::new(env!("CARGO_PKG_NAME"), env!("CARGO_PKG_VERSION")))
            .with_instructions("Read spaceenv_workflow and spaceenv_capabilities before evaluating models. Native Rust only. Preserve frames, units, registered data identities, missing states and model limitations. Native T96 is available with explicit GSM inputs or IGRF coupling; geographic radiation mapping is not provided.")
    }
}
