# MCP server and agent skill

The optional **spaceenv-mcp** package is a standalone Rust stdio MCP server.
It directly calls the native `spaceenv` crate. Rust applications can continue
to depend on the library alone; the root crate has no MCP, Tokio or Python
dependency. There is no Python/Fortran model service, network listener,
automatic download or file-writing tool.

## Build and connect

From the repository root:

```sh
cargo build --release --locked --manifest-path mcp/Cargo.toml
mcp/target/release/spaceenv-mcp --version
```

On Windows the binary ends in `.exe`. Configure the MCP client to launch the
absolute binary path over stdio. The server uses the pinned official Rust
SDK, `rmcp =3.16.0`. Standard input/output carry MCP JSON-RPC, not a custom
scientific protocol. Startup errors go to stderr. `--help` and `--version`
are standalone CLI actions and do not start an MCP session.

Optional startup input registration:

```sh
mcp/target/release/spaceenv-mcp --cof igrf14=/chosen/data/IGRF14.COF --ae8min ae8min=/chosen/data/ae8min.asc
```

Each flag takes `ID=PATH`. Valid IDs contain 1..64 ASCII letters, digits,
underscores or hyphens, with no duplicate IDs across input categories.
`--cof` registers supported IGRF/WMM COF; the four flags `--ae8min`,
`--ae8max`, `--ap8min`, `--ap8max` select exact historical map families.
All files are caller-supplied, read once, validated and identified by SHA-256
of the exact parsed bytes. Files above 128 MiB, duplicate IDs and unsupported
formats fail startup. Tool calls use IDs, not paths; they cannot read other
files or modify registered inputs. Local paths are not returned in results.

No startup inputs are required for capabilities, the workflow, atmosphere,
Chapman or statistical boundary calculations. Magnetic and radiation tools
then explicitly report missing input IDs. Dataset and model licensing remains
the caller's responsibility; registration is not permission to redistribute.

## Available tools

Read `spaceenv_capabilities` first. The schemas returned by `tools/list`
describe every argument; unknown fields are rejected for calculation tools.
All tools are read-only, idempotent and closed-world.

| Tool | Inputs and outputs | Scientific boundary |
| --- | --- | --- |
| `spaceenv_capabilities` | Version, registered input hashes, exact energy nodes, limits and unsupported models | Lists actual runtime capabilities |
| `spaceenv_workflow` | Compiled-in Skill entrypoint and connection reference | Same source files as the distributed skill |
| `spaceenv_magnetic_field` | COF ID, decimal year, WGS84 latitude/longitude deg and height km; NED T and nT | Internal IGRF/WMM only; coefficient time/height domains enforced |
| `spaceenv_t96_field` | Explicit pressure nPa, Dst/IMF GSM nT, dipole tilt rad and position GSM Re; external GSM nT | Native T96 only; see [T96 domain and exterior convention](T96.md) |
| `spaceenv_magnetosphere_field` | COF ID/year, ECEF m and explicit Sun direction/drivers; separate internal/external/total ECEF T | Derives GSM north/tilt from same coefficient epoch; not observed global field |
| `spaceenv_magnetic_trace` | COF ID, year, seed ECEF m, direction and explicit integration parameters; ECEF m/T samples and stop reason | Fixed-state geometry; optional `external_t96` object enables native coupling; omission keeps internal-only mode |
| `spaceenv_radiation_spectrum` | Map ID, native historical L, B/B0 and MeV thresholds; omnidirectional integral m^-2 s^-1 | No geographic mapping, differential spectrum, dose or observation inference |
| `spaceenv_magnetopause` | nPa, upstream GSM Bz nT, polar angles rad; model Earth radii | Shue1998 statistical geometry, independent of the internal field |
| `spaceenv_us1976` | Geometric altitude 0..70000 m; kg/m^3, Pa and K | Lower-atmosphere subset |
| `spaceenv_nrlmsise00` | Explicit UTC day/seconds, rad/m geometry, apparent solar hours, observed daily/81-day F10.7 and daily or seven-slot Ap; SI species, density, temperatures | No implicit time, activity history or solar direction |
| `spaceenv_chapman` | Explicit layer peak, scale height, query height and finite vertical bounds; m^-3 and m^-2 | Parameterized layer, not IRI/global forecast/slant propagation |

Radiation and boundary calls accept 1..256 thresholds/angles. Traces accept
1..2048 attempted steps, inner spherical radius >= 6378137 m and arc-length
limit <= 1e9 m. Coupled traces also require outer radius plus maximum step
to stay below 60 T96 Earth radii (6371.2 km each); the native trace API performs the remaining parameter checks.
Each trace includes the request settings and termination reason. A local
step-error tolerance is not a global accuracy guarantee or a topology proof.

Successful calculation results provide structured JSON and a text fallback.
They include `status: "ok"` and `library_version`. Computational/domain errors
are tool errors (`isError: true`) with structured code/message, never a zero
field or flux. Invalid JSON arguments, wrong types, unknown fields or unknown
tools are rejected by the protocol/schema layer. Missing radiation values
remain `unavailable_or_below_resolution` with null flux inside a successful
result. Do not confuse missing values with zeros or tool-level errors.

NRLMSISE-00 returns its explicit activity/time/geometry inputs; magnetic and
radiation results retain registered source identities. The adapter performs
serialization and documented T-to-nT presentation conversion, without changing the selected library model domains.

## Skill

The canonical skill is
[skills/spacelibre-spaceenv/SKILL.md](../skills/spacelibre-spaceenv/SKILL.md).
Copy the entire skill folder into the client's skill directory. Codex users
normally use their user skills directory, then reload discovery and invoke
`$spacelibre-spaceenv`. No remote endpoint or account is required.

The skill routes requests to actual tools and preserves historical magnetic
coordinates, units, missing states, input identity and model/observation
distinctions. Its [connection reference](../skills/spacelibre-spaceenv/references/CONNECTION.md)
contains generic client configuration. The workflow tool embeds these exact
files at compile time, so an executable must be rebuilt when the skill changes.

Geographic/differential AE8/AP8, OMNI/GOES and auroral models remain
explicitly unsupported. Native T96 is described separately; adding MCP and
a skill does not implement the remaining models.
See the [native implementation backlog](RUST-INTEGRATION.md).

Native differential spectra are now supported at explicit historical L and B/B0.
Use `Ae8Ap8Map::differential_flux`, or `spaceenv_radiation_spectrum` with
`differential: true`. The fixed +/-0.001 MeV stencil returns m^-2 s^-1 MeV^-1;
both endpoints must lie inside the actual quantized map and be available.
Missing endpoints remain missing, and negative/nonfinite differences are errors.
The default MCP request remains integral. Geographic mapping is still pending.
