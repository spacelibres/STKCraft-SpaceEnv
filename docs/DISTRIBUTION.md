# Source distribution contents

The files listed in `PUBLICATION.json` define this source package. The inventory
records each file's SHA-256; it does not recursively hash itself.

## Included

- Runtime Rust modules and required compiled-in numerical coefficients.
- Cargo metadata, the pinned dependency lockfile and build configuration.
- English API/model/data guidance, version policy and changelog.
- Complete project and third-party license notices.
- The supplied Albatross SVG with its original attribution.
- Shared viewer interface styles in `web/spaceenv.css`.
- An optional Python T96 wrapper and pinned external-dependency instructions
  in `models/t96/`; upstream numerical source is not redistributed.
- An optional geographic radiation wrapper in `models/ae8ap8/`, with external
  SpacePy/IRBEM dependency instructions and no bundled native code or maps.
- A separate original magnetic-only stepping application in
  `applications/particle_motion/`, outside the Rust environment library.

## Not included

- External environment datasets and downloaded product files.
- Test sources, fixtures and generated comparison outputs.
- Development utilities, local viewer/report applications and generated demonstrations.
- Build caches, generated documentation and machine-specific configuration.

The required NRLMSISE-00 coefficient arrays in `src/` are part of the runtime
implementation and retain their MIT notice. Other environment datasets must
be supplied separately as described in [DATA.md](DATA.md).

## Integrity and compatibility

The build workflow verifies inventory identities, version consistency,
production compilation, linting and API documentation. Runtime interfaces and
limitations are described in [MODELS.md](MODELS.md). These checks do not replace
validation of a caller's input data or the assessment of model suitability.


The optional `models/spaceweather` adapters contain original parsing and
validation code. Scientific dependencies, Earth-orientation tables and
NASA/NOAA products are obtained separately and are not included in this tree.


`models/goes_science` contains original scientific-product adapters only.
Downloaded NetCDF files, instrument documentation, screenshots, diagnostic
outputs and local verification fixtures remain excluded.


The optional `models/aurora` component contains original forecast parsing and
query code. Provider model source, forecast grids and local visualization
artifacts are not redistributed.


The downstream particle application includes original numerical stepping code
and English API guidance only. Its local frozen-field scenarios, generated
trajectories, model/reference data, diagnostics, tests and viewer are excluded.
## Optional GLOW interface

`models/glow` contains original interface code and a preserved external
license notice, without external model source, tables, datasets or binaries.
The external GLOW academic research terms remain applicable; the project's
MIT license does not grant broader rights to that model. Generated local
emission profiles, tests and screenshots are excluded from publication.

## Optional precipitation interface

`models/ovationprime` contains original explicit-input interface/driver code
and an unchanged LGPL license notice only. External model source, coefficient
tables, reader checkouts, compatibility packages, raw OMNI products, generated
grids, numerical fixtures and tests are excluded. Original GLOW moment
reconstruction code does not imply a bundled global optical dataset.

AACGM-v2 coefficient packages, global calculation checkpoints, signed optical
volumes, display regrids and local interface tests remain excluded. Public
GLOW geographic helpers are original interface code, not a bundled global
optical dataset or a replacement for separately licensed numerical models.

The differential GOES reader adds original parsing/validation code only. The
five-day source audit, downloaded NetCDF products, generated spectra, coordinate
review tools, screenshots and local viewer remain outside this distribution.

Native GOES BRF parsing and nominal telescope-cone geometry are original
interface code. Instrument PDF references, observed vectors, derived viewing
angles, local tests and figures are not bundled. Nominal cones do not imply
a distributed detector response, on-orbit alignment calibration or particle
model validation dataset.

The original AE8/AP8 wrapper also exposes the provider's differential output
selector. Historical maps and native libraries remain external dependencies;
generated spectra, CSV/JSON outputs, local plotting tools, tests and figures
are excluded from the public distribution.

Native-hour planning and final-EOP rotation helpers are original interface
code. OMNI records, orientation tables, computed field states, local playback,
tests, figures and the viewer remain excluded. No time-dependent MHD solver
or observational reconstruction is distributed by those helpers.
