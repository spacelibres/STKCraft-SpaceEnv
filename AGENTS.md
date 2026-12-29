# Contribution and completion rules

Every verified milestone must update the applicable version and documentation, be committed, and be pushed to https://github.com/spacelibres/STKCraft-SpaceEnv. A local commit alone does not complete the work. Do not request repeated permission for an already authorized push.

Run checks appropriate to the change and review the actual staged files. Public documentation must be in English and match the code. Exclude test materials, screenshots, external datasets, downloads, generated local reports and machine-specific information. Publish only the reviewed distribution tree.

Verify the remote commit identity and build status before reporting completion. Report the commit URL. If pushing fails, explain the cause and resolve it rather than claiming completion. Preserve published tags and advance public history normally; destructive history changes require explicit authorization.
## Scientific visualization

Use opaque pure black (`#000000`) for the scientific canvas, page, stage and
panel backgrounds. Do not add decorative background gradients, stars or
noise. Preserve scientific particle/field colors and the approved logo.
Keep the main scene free of explanatory paragraphs: retain short labels,
essential controls, UTC, quantitative readouts and units; place model
contracts, limitations and provenance in collapsed source details.
Verify the actual desktop/mobile render, including background pixels and
panel placement. Do not change scientific data or scales to obtain an effect.

## Native Rust library contract

Production environment capabilities must be implemented in Rust and callable from an independent Cargo consumer. Do not substitute Python, PyO3, interpreter services or external model subprocesses for native implementations. Local reference prototypes are not production capabilities and must remain outside the published tree. Keep native implementation status, units, errors and validation scope explicit. Compile and run the documented Rust consumer before each release. Missing model implementations remain explicitly unsupported until their native APIs and numerical verification are complete.

## MCP and skill contract

Maintain the standalone native Rust MCP server and its companion skill with the library. Keep tool schemas, units, source identities, error/missing states and supported model coverage aligned. Verify real MCP client calls before release. The adapter must not add runtime dependencies to the root library or invoke external model processes. Publish production server/skill sources only; keep validation clients and local input data private.

## Build artifact retention (mandatory)

Use a single root target directory for library, MCP, consumer and publication checks. Do not create per-version target trees or override CARGO_TARGET_DIR to separate caches. Disable incremental compilation and dev/test debug symbols. Before finishing a build/test/release, retain only the latest verified deliverable, then run cargo clean to remove temporary compiler output, dependencies and incremental caches. Check live executable references before removing old deliverables; switch to the verified latest executable first. Keep one latest successful deliverable, without historical version copies or duplicate debug/release binaries. Source, input datasets, provenance and numerical verification reports are not compiler waste. Report any failed cleanup and remaining paths. Verify the retained executable version and operation. Cleanup is a required completion gate.
