# Connect to SpaceEnv

From a reviewed SpaceEnv checkout, build the separate Rust server:

```sh
cargo build --release --locked --manifest-path mcp/Cargo.toml
```

The binary is `mcp/target/release/spaceenv-mcp` (`.exe` on Windows). Use its
absolute path in the MCP client's stdio configuration. No Python interpreter
or model subprocess is needed. Do not put a shell command into the executable
field. The server writes protocol messages only to stdout.

Generic MCP client configuration (replace the explicit local paths):

```json
{
  "mcpServers": {
    "spaceenv": {
      "command": "/absolute/path/spaceenv-mcp",
      "args": ["--cof", "igrf14=/chosen/data/IGRF14.COF", "--ae8min", "electrons_min=/chosen/data/ae8min.asc"]
    }
  }
}
```

Flags may repeat with distinct IDs. `--cof` accepts supported IGRF/WMM COF;
`--ae8min`, `--ae8max`, `--ap8min`, `--ap8max` select the exact historical map
family. Every flag requires `ID=PATH`. IDs use 1..64 ASCII letters, digits,
underscores or hyphens and are globally unique. No input file is bundled.
Malformed inputs, duplicate IDs and files exceeding 128 MiB stop startup.

Starting with no input flags is valid: capability/workflow, atmosphere,
Chapman and statistical-boundary tools remain available. Magnetic and
radiation tools then report a missing registered input.

After connection, call `spaceenv_capabilities`. Use the returned IDs and
actual quantized energy nodes; do not assume rounded nominal endpoints.
For example, with the IDs above and explicitly supplied native coordinates:

```json
{
  "name": "spaceenv_radiation_spectrum",
  "arguments": {
    "map_id": "electrons_min",
    "native_l": 3.0,
    "native_b_over_b0": 1.0,
    "energies_mev": [0.5, 1.0, 2.0]
  }
}
```

This is an integral spectrum at explicit historical magnetic coordinates,
not a geographic LEO/GEO evaluation. It does not establish the caller's L
and B/B0 for a spacecraft. Preserve null/missing states and the source hash.

To install this skill in Codex, copy the entire `spacelibre-spaceenv` folder
into your Codex skills directory and reload skill discovery. The MCP tool
`spaceenv_workflow` also returns the compiled-in SKILL.md. Build again after
changing the skill so the executable and distributed instructions agree.
