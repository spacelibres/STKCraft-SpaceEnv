# Source distribution contents

The files listed in `PUBLICATION.json` define this source package. The inventory
records each file's SHA-256; it does not recursively hash itself.

## Included

- Standalone native Rust MCP adapter in `mcp/`, with its independent Cargo lockfile.
- English agent skill and connection reference in `skills/spacelibre-spaceenv/`.
- Runtime Rust modules and required compiled-in numerical coefficients.
- Cargo metadata, the pinned dependency lockfile and build configuration.
- English API/model/data guidance, version policy and changelog.
- Complete project and third-party license notices.
- The supplied Albatross SVG with its original attribution.
- Shared viewer interface styles in `web/spaceenv.css`.

## Not included

- Python reference prototypes, application scripts and external model executables.
- External environment datasets and downloaded product files.
- Test sources, fixtures and generated comparison outputs.
- Development utilities, local viewer/report applications and generated demonstrations.
- Build caches, generated documentation and machine-specific configuration.

The required NRLMSISE-00 coefficient arrays in `src/` are part of the runtime
implementation and retain their MIT notice. Other environment datasets must
be supplied separately as described in [DATA.md](DATA.md).

## Integrity and compatibility

The build workflow verifies inventory identities, version consistency,
production compilation, linting, API documentation and a standalone Rust consumer
compiled directly from the integration guide. No scientific Python packages
are installed by the production workflow. Runtime interfaces and
limitations are described in [MODELS.md](MODELS.md). These checks do not replace
validation of a caller's input data or the assessment of model suitability.
