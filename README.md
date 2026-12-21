<p align="center">
  <img src="assets/albatross.svg" width="112" alt="Albatross logo">
</p>

# STKCraft-SpaceEnv

**Explicit-input space-environment models and data readers for scientific computing in Rust.**

Version **0.1.60** · Rust 2021 · GitHub source distribution

SpaceEnv is a foundation library alongside time and geometry libraries. It
answers environment questions from explicit model inputs, coefficients and
activity records. It does not own a spacecraft scenario or orbit propagator.

## Get started

Pin the reviewed Git tag in your application's `Cargo.toml`:

```toml
[dependencies]
spaceenv = { git = "https://github.com/spacelibres/STKCraft-SpaceEnv.git", tag = "v0.1.60" }
```

```rust
use spaceenv::{atmosphere::us1976, ionosphere::ChapmanAlpha};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let air = us1976(30_000.0)?;
    println!("Density at 30 km: {} kg/m^3", air.density_kg_m3);

    let electrons = ChapmanAlpha::new(1e12, 300_000.0, 50_000.0)?;
    println!("Ne at 400 km: {} m^-3", electrons.density(400_000.0)?);
    println!("Vertical TEC: {} m^-2", electrons.vertical_tec(100_000.0, 1_000_000.0)?);
    Ok(())
}
```

These numbers are explicit example parameters, not global model defaults.
This example needs no external dataset. Publication to crates.io remains
disabled; use the Git dependency above.

## Implemented modules

| Module | Available functionality | Important boundary |
| --- | --- | --- |
| `atmosphere` | US1976 subset; NRLMSISE-00 neutral species, temperatures and mass densities | US1976: geometric 0–70 km; NRLMSISE-00 wrapper: 0–1000 km, standard physical switches and explicit activity |
| `flux` | SOLMAG and CelesTrak readers; explicit F10.7 policies and NRLMSISE-00 history inputs | No silent observed/predicted substitution, gap filling or activity fallback |
| `magnetic` | IGRF/WMM NED and full ECEF fields; adaptive field-line tracing; explicit GSM composition; statistical boundary geometry | Supply coefficients, epoch and frames; external T96 is optional and statistical boundaries remain independent |
| `eclipse` | Solar visibility using explicit spherical-source/occluder geometry | Geometry only; no ephemeris or propagation |
| `irradiance` | Direct solar, receiving-plane projection, uniform-sphere infrared and Lambertian albedo | Explicit geometry and parameters; not surface temperature or a force model |
| `radiation` | Historical AE-8/AP-8 map parsing and omnidirectional integral flux | Native historical `L`, `B/B0` and MeV inputs; no automatic modern-field coordinate conversion |
| `ionosphere` | Parameterized Chapman-alpha density and finite-height vertical TEC | Not IRI, a global ionosphere forecast, or a radio-link solver |
| `debris` | MASTER PRB/CPM/PRM/STR/CPE and spectrum readers; density cells, background queries and bounded helpers | Licensed inputs are not included; no complete arbitrary-orbit flux or collision-risk solver |
| `time` | UTC decimal-year conversion through `stkcraft-time` | Calendar/time-scale inputs remain explicit |

Read [model coverage and conventions](docs/MODELS.md) before combining modules.
Availability of a parser is not evidence of complete physical-model coverage.

The optional [GLOW interface](models/glow/README.md) supplies conditional
volume-emission columns through a separately obtained historical model. Its
external academic research license remains distinct from this project's MIT
interface code. No external model, table or observation product is bundled.

## Data and units

External coefficients, activity files and licensed population databases are
supplied by the caller. This repository does **not** redistribute them.
NRLMSISE-00's required numerical coefficient tables are production code and
remain in `src/atmosphere/nrlmsise00/` with their original notice.

Units follow each public API's documented fields. Many outputs are SI, but
the API is deliberately **not universally SI**: `magnetic::Geodetic` takes
degrees and kilometres, AE-8/AP-8 takes MeV and native magnetic coordinates,
and several raw MASTER accessors retain documented native units. Read
[the data guide](docs/DATA.md) and the generated API documentation.

## Build and API documentation

```sh
git clone --branch v0.1.60 https://github.com/spacelibres/STKCraft-SpaceEnv.git
cd STKCraft-SpaceEnv
cargo check --locked --lib
cargo doc --locked --no-deps
```

Open `target/doc/spaceenv/index.html`. The release is checked with Rust
**1.99.1**; no older minimum Rust version is claimed.

Direct dependencies are pinned to `stkcraft-time =0.1.30` and `libm =0.2.16`.
`Cargo.lock` is included for reproducible repository builds. A downstream
application should commit its own lockfile as well.

## Source distribution

This repository contains runtime Rust modules, English documentation, required
license notices and the supplied logo. `PUBLICATION.json` lists the distributed
files and their SHA-256 identities. External datasets, test fixtures,
development tools and generated artifacts are not part of the source package.
See [distribution contents](docs/DISTRIBUTION.md).

Use each model within its documented input domain. Parsing a file or compiling
the library does not establish observational accuracy or complete model coverage.

## Version and compatibility

`Cargo.toml`, `Cargo.lock`, this README, `PUBLICATION.json`, the annotated Git
tag and the GitHub release must agree on **0.1.60**. Published tags are
immutable. This is a `0.x` API; compatibility changes and limitations are
recorded in [CHANGELOG.md](CHANGELOG.md). See [versioning](docs/VERSIONING.md).

## License and attribution

Project-owned code is available under the [MIT license](LICENSE).
The NRLMSISE-00 adaptation retains its upstream MIT notice. The AE-8/AP-8
adaptation in `src/radiation/ae8ap8.rs` is **LGPL-3.0-or-later**, not MIT;
its complete license is retained in the same directory. Package metadata
therefore declares `MIT AND LGPL-3.0-or-later`.

The Albatross logo is the exact SVG supplied from
[STKCraft_web](https://github.com/spacelibres/STKCraft_web/blob/main/public/brand/albatross.svg).
Its provenance and upstream MIT notice are retained in [assets](assets/README.md).
See [NOTICE](NOTICE) and [third-party attribution](THIRD_PARTY.md).

Model names identify supported scientific inputs and interfaces. Attribution
to a model or data publisher does not imply endorsement of this project.

The optional [OP2010 electron interface](models/ovationprime/README.md) returns
hemispheric energy/number flux with explicit drivers and pinned external
coefficients. Its LGPL model dependency is obtained separately. Conditional
GLOW spectral reconstruction conserves both moments without claiming a unique
physical spectrum or an observed global aurora.

Optional GLOW column placement accepts same-UTC magnetic coordinates through
separately installed AACGM-v2. It retains coordinate identity and diagnostic
fit errors; the resulting fixed geodetic columns do not imply modern
magnetic-background coupling or global optical-observation accuracy.

GOES scientific adapters include calibrated electron/proton differential
spectra with explicit angular and energy units, per-channel quality and native
averaging support. These local observations are distinct from historical
omnidirectional radiation models and do not establish a global measured map.
