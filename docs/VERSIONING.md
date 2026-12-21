# Version policy

Current release: **0.1.45**, Git tag **v0.1.45**.

1. `Cargo.toml`, the root package in `Cargo.lock`, `PUBLICATION.json`, the
   README's version/pinned dependency tag, the annotated Git tag and the GitHub
   release must identify the same version.
2. Published tags and releases are immutable. Corrections receive a new
   version; a published tag is never moved to a different commit.
3. For this `0.x` library, a minor increment identifies an intentionally
   incompatible public interface change. Patch increments identify compatible
   fixes, documentation/distribution updates or additive changes with their
   scope recorded in `CHANGELOG.md`.
4. A commit does not automatically create a release. Only reviewed source
   versions are published and tagged.
5. Model editions, coefficient epochs, activity-product dates and external
   dataset versions are independent of the package version. Record them
   separately; never use the package version to imply a newer physical model.
6. Direct dependencies are pinned to the verified versions. Dependency updates
   require an explicit change, updated lockfile and fresh verification.
7. crates.io publication remains disabled by `publish = false`; this release
   authorizes a GitHub source distribution only.

The public workflow verifies inventory and version consistency. Test outputs and generated build products are excluded from the source package.
