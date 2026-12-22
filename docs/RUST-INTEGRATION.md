# Rust integration

SpaceEnv is a Rust library. Its production runtime is the `spaceenv` crate
and its Cargo dependencies. Calling it does not start Python or an external
model executable. Importing a Rust module does not enable an unported model.

Pin the Git tag shown in the README. Use the following program in your own
Cargo application's `src/main.rs`. It runs without data; optional positional
arguments enable caller-supplied IGRF/WMM coefficients and an AE8-MIN ASCII map:

```rust
use spaceenv::{
    atmosphere::us1976,
    ionosphere::ChapmanAlpha,
    magnetic::{Geodetic, GsmFrame, MagneticModel, Shue1998, T96Input, T96},
    radiation::{Ae8Ap8Map, Ae8Ap8Model, IntegralFlux},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let air = us1976(30_000.0)?;
    let layer = ChapmanAlpha::new(1e12, 300_000.0, 50_000.0)?;
    let boundary = Shue1998::new(2.0, -5.0)?;
    println!("density_kg_m3={}", air.density_kg_m3);
    println!("electron_density_m3={}", layer.density(400_000.0)?);
    println!("vertical_tec_m2={}", layer.vertical_tec(100_000.0, 1_000_000.0)?);
    println!("magnetopause_nose_re={}", boundary.nose_re());

    let external = T96::new(T96Input {
        dynamic_pressure_npa: 2.0, dst_nt: -20.0,
        imf_by_gsm_nt: 2.0, imf_bz_gsm_nt: -5.0, dipole_tilt_rad: 0.3,
    })?;
    println!("external_gsm_nt={:?}", external.field_gsm_nt([-5.1, 0.3, 2.8])?);

    if let Some(path) = args.first() {
        let model = MagneticModel::parse(&std::fs::read_to_string(path)?)?;
        let field = model.evaluate(2025.0, Geodetic::new(0.0, 0.0, 400.0))?;
        println!("internal_field_total_t={}", field.total_t());
        // Prescribed Sun direction, not an ephemeris for the coefficient year.
        let north = model.centered_dipole(2025.0)?.north_axis_ecef();
        let frame = GsmFrame::new([1.0, 0.0, 0.0], north)?;
        let coupled_external = T96::new(T96Input {
            dipole_tilt_rad: frame.dipole_tilt_rad(), ..external.input()
        })?;
        let combined = model.with_external_field_ecef(
            2025.0, [20_000_000.0, 1_000_000.0, 5_000_000.0], &frame,
            |gsm| coupled_external.field_gsm_nt(gsm),
        )?;
        println!("combined_ecef_t={:?}", combined.total_ecef_t);

    }
    if let Some(path) = args.get(1) {
        let map = Ae8Ap8Map::parse_ascii(Ae8Ap8Model::Ae8Min, &std::fs::read_to_string(path)?)?;
        // Explicit native historical map coordinates, NOT a geographic position.
        match map.integral_flux(3.0, 1.0, 1.0)? {
            IntegralFlux::Available { flux_m2_s, .. } => {
                println!("ae8min_integral_m2_s={flux_m2_s}");
            }
            IntegralFlux::UnavailableOrBelowResolution => {
                println!("ae8min_integral=unavailable_or_below_resolution");
            }
        }
    }
    Ok(())
}
```

The CI workflow compiles and runs this exact program as an independent Cargo
consumer. Optional file paths require the matching original format, epoch
coverage and model identity. Compilation alone does not validate external
data; numerical verification records remain separate.

## Calling conventions

- Pass explicit coefficients, dates, frames and activity records. There is
  no hidden download, interpreter, global scenario or fallback model.
- Magnetic geodetic inputs use degrees and kilometres; fields use tesla.
  Statistical boundary radii use model Earth radii. These are independent
  calculations, not an automatically coupled magnetosphere solution.
- AE8/AP8 accepts historical native `L`, `B/B0` and MeV; integral output uses
  m^-2 s^-1. Geographic conversion remains unimplemented; per-MeV differential spectra
  require explicit native historical magnetic coordinates. An unavailable result must not become zero.
- `with_external_field_ecef` and field-line tracing accept caller-owned Rust
  callbacks. The callback must obey the documented units and frames. The bundled `T96` implementation can supply that callback with explicit
  model inputs; a generic callback alone does not identify a model.
- Ephemerides, Earth orientation and orbit propagation belong to the caller
  or geometry/time libraries. A renderer consumes results outside this crate.

## Native implementation backlog

| Capability | Current Rust status | Required next implementation |
| --- | --- | --- |
| T96 external magnetic field | Native Rust implemented | See [T96](T96.md) for driver/coordinate domains and comparison limits |
| Geographic AE8/AP8 | Not implemented; native map-coordinate integral evaluator exists | Historical field and magnetic-coordinate mapping, separate from modern IGRF |
| Differential AE8/AP8 | Native fixed +/-0.001 MeV stencil implemented | Explicit historical coordinates; no geographic conversion |
| OMNI/GOES scientific products | Not implemented; existing SOLMAG/CelesTrak readers are separate | Native parsing, timestamps, quality masks, calibrated units and format boundaries |
| OP2010 / GLOW / global aurora | Not implemented; Chapman-alpha is a separate parameterized model | Model/license assessment, native numerical implementation and validation |
| Particle trajectories and rendering | Downstream application responsibility | Consume Rust fields/fluxes without moving application logic into the environment library |

Reference prototypes from earlier releases are excluded from the production
distribution. They are evidence for future work, not alternative runtime
backends. Each model becomes supported only when its native Rust API, error
behavior, documented conventions and numerical checks are completed together.

Native differential spectra are now supported at explicit historical L and B/B0.
Use `Ae8Ap8Map::differential_flux`, or `spaceenv_radiation_spectrum` with
`differential: true`. The fixed +/-0.001 MeV stencil returns m^-2 s^-1 MeV^-1;
both endpoints must lie inside the actual quantized map and be available.
Missing endpoints remain missing, and negative/nonfinite differences are errors.
The default MCP request remains integral. Geographic mapping is still pending.
