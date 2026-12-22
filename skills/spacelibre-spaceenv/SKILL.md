---
name: spacelibre-spaceenv
description: Query SpaceEnv's native Rust space-environment models through its MCP server, or integrate the Rust crate. Use for geomagnetic fields and field lines, historical AE8/AP8 integral spectra, neutral atmospheres and explicit Chapman layers; retain model-specific coordinates, units and input identities.
---

# SpaceEnv

Use the native `spaceenv` crate for Rust integration, or the standalone
`spaceenv-mcp` server for tool calls. They use the same numerical library.
The MCP adapter is a separate Rust package; it is not a library dependency.

## Select a supported calculation

Inspect `spaceenv_capabilities` for the running version, actual model coverage
and registered coefficient/map IDs. Read current `tools/list` schemas; do not
invent tools or parameters from a model's name. If the MCP server is absent,
use the [connection guide](references/CONNECTION.md). For a Rust integration,
use the repository's `docs/RUST-INTEGRATION.md` (local authoring copy:
`publication/docs/RUST-INTEGRATION.md`).

| User needs | Tool | Required distinction |
| --- | --- | --- |
| Internal IGRF/WMM at a geographic point | `spaceenv_magnetic_field` | COF ID, UTC decimal year, WGS84 degrees/km; NED tesla and nT |
| Native external T96 field | `spaceenv_t96_field` | Explicit GSM Re/nT, tilt rad and solar-wind/Dst drivers; external field only |
| Combined internal + T96 field | `spaceenv_magnetosphere_field` | ECEF m/T, COF year and explicit same-state Sun direction/drivers; retain source components |
| Fixed-state magnetic field geometry | `spaceenv_magnetic_trace` | ECEF metres/tesla, explicit bounds/direction; optional `external_t96` coupling, otherwise internal only |
| Trapped-particle integral spectrum | `spaceenv_radiation_spectrum` | Map ID, native historical L and B/B0, explicit MeV thresholds; omnidirectional m^-2 s^-1 |
| Statistical magnetopause | `spaceenv_magnetopause` | nPa, GSM Bz nT, polar angle rad; dimensionless model Earth radii |
| Lower neutral atmosphere | `spaceenv_us1976` | Geometric altitude 0..70000 m; SI outputs |
| Higher neutral atmosphere | `spaceenv_nrlmsise00` | Explicit UTC day/seconds, geodetic radians/metres, apparent solar hours, observed F10.7 and daily/history Ap |
| Parameterized electron layer | `spaceenv_chapman` | Explicit layer peak, scale height and finite integration bounds; density m^-3 and vertical TEC m^-2 |

Register original COF and ASCII radiation maps through startup flags; use
only their returned IDs in calls. Requests cannot open arbitrary paths.
When required data or physical drivers are absent, identify the missing
inputs rather than substituting invented values. Do not automatically
download or redistribute licensed datasets.

## Preserve scientific meaning

- Report the actual model, source ID/hash, epoch or explicit activity inputs,
  coordinate frame, quantity and unit. These are statistical/parameterized
  models unless a tool explicitly identifies an observation product.
- AE8/AP8 L is not geometric radius. Historical B/B0 is not modern B/Bmin.
  Geographic LEO/GEO mapping is currently unsupported. Do not infer them using IGRF, a dipole and present those approximations as native historical coordinates.
- Preserve `unavailable_or_below_resolution` with null flux; never replace it
  with zero, interpolate over it, or convert an error into a physical result.
- Field-line integration follows a fixed-state vector field. It is not
  charged-particle motion. Retain the stopping reason; a step/arc/radius limit
  does not establish open or closed magnetic topology. Local RK4 tolerance
  does not certify global accuracy.
- The internal field, statistical magnetopause and radiation maps remain
  separate models. Their simultaneous display does not establish a coupled
  magnetosphere or a same-UTC global observation.
- Native T96 uses finite explicit driver/position domains, not a universal
  calibration guarantee. Coupled tools derive tilt from the same coefficient
  year and caller Sun direction. Preserve its historical reference-dipole
  subtraction outside the model magnetopause; modern IGRF does not cancel it
  exactly. Never replace the native T96 boundary with the separate Shue model.
- OMNI/GOES scientific readers, OP2010 and GLOW are not native capabilities
  yet. Do not launch reference prototypes as a backend. A generic external
  callback does not by itself identify or implement a physical model.

On a tool error, correct the explicit request or obtain the missing input.
Do not repeatedly retry an unchanged unsupported calculation. For a visual
output, plot the returned physical quantity and mask with its actual scale
and units; model-derived values must not be labelled measurements.

Native differential spectra are now supported at explicit historical L and B/B0.
Use `Ae8Ap8Map::differential_flux`, or `spaceenv_radiation_spectrum` with
`differential: true`. The fixed +/-0.001 MeV stencil returns m^-2 s^-1 MeV^-1;
both endpoints must lie inside the actual quantized map and be available.
Missing endpoints remain missing, and negative/nonfinite differences are errors.
The default MCP request remains integral. Geographic mapping is still pending.
