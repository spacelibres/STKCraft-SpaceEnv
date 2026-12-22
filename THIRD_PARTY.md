# Third-party attribution

The project MIT license does not replace the notices below.

| Material | Origin | License / retained notice |
| --- | --- | --- |
| NRLMSISE-00 engine and coefficient adaptation | Steven Michael's satkit, commit `30dd3fcb3bf7dbdfe9429c9d56ac6fc74b8ca77b` | MIT; `src/atmosphere/nrlmsise00/LICENSE-MIT` and source headers |
| AE-8/AP-8 TRARA1/TRARA2 adaptation | IRBEM-LIB `AE8_AP8.f`; copyright 1987 D. Bilitza, 2007 S. Bourdarie; Rust adaptation 2026 SpaceEnv contributors | LGPL-3.0-or-later; `src/radiation/LICENCE-LGPL-3.0` and `src/radiation/ae8ap8.rs` |
| Albatross SVG | Supplied STKCraft_web brand asset | Upstream MIT notice in `assets/ALBATROSS-LICENSE`; exact asset provenance in `assets/README.md` |
| T96 external-field kernel | Nikolai Tsyganenko model; MIT geopack port by Sheng Tian at commit `ab7efdc824b6613036648e21c18ee2ea413cf080`; native Rust adaptation | MIT; `src/magnetic/t96/LICENSE-MIT`; original notice retained |
| `libm` | crates.io package pinned by Cargo metadata | Dependency license remains in its own distribution |
| `stkcraft-time` | crates.io package pinned by Cargo metadata | Dependency license remains in its own distribution |

The NRLMSISE-00 model is by Picone, Hedin and Drob; its C implementation is
by Dominik Brodowski. The Rust adaptation uses explicit independent input/state
and exposes the documented SI quantities; the upstream MIT attribution is
retained.

The radiation adaptation preserves historical contour interpolation and
removes mutable COMMON-style global state. The source's change/copyright
notice and complete LGPL text are included. The repository's combined SPDX
expression is `MIT AND LGPL-3.0-or-later`; it must not be described as entirely
MIT-licensed.

Environment datasets are obtained separately from their publishers under their
own terms. Dataset permissions are distinct from the source-code licenses
listed above. Brand attribution does not imply institutional endorsement.

The separate MCP adapter uses the official `rmcp` Rust SDK (Apache-2.0),
Tokio (MIT), Serde/serde_json (MIT OR Apache-2.0) and sha2
(MIT OR Apache-2.0), pinned in `mcp/Cargo.toml` and its own lockfile.
Their source and notices remain in their dependency distributions.
These are adapter dependencies, not dependencies of the root Rust library.
