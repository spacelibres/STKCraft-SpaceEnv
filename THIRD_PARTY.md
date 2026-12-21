# Third-party attribution

The project MIT license does not replace the notices below.

| Material | Origin | License / retained notice |
| --- | --- | --- |
| NRLMSISE-00 engine and coefficient adaptation | Steven Michael's satkit, commit `30dd3fcb3bf7dbdfe9429c9d56ac6fc74b8ca77b` | MIT; `src/atmosphere/nrlmsise00/LICENSE-MIT` and source headers |
| AE-8/AP-8 TRARA1/TRARA2 adaptation | IRBEM-LIB `AE8_AP8.f`; copyright 1987 D. Bilitza, 2007 S. Bourdarie; Rust adaptation 2026 SpaceEnv contributors | LGPL-3.0-or-later; `src/radiation/LICENCE-LGPL-3.0` and `src/radiation/ae8ap8.rs` |
| Albatross SVG | Supplied STKCraft_web brand asset | Upstream MIT notice in `assets/ALBATROSS-LICENSE`; exact asset provenance in `assets/README.md` |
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


The optional Python T96 wrapper obtains `tsssss/geopack` at the commit recorded
in `models/t96/PROVENANCE.json`; its source is not redistributed here. The
Python project declares MIT (copyright Sheng Tian); the physical T96 model
is by Nikolai Tsyganenko. The dependency and original model terms apply when
obtaining model implementations. NumPy and SciPy retain their own dependency
licenses. This optional installation does not change the Rust package SPDX.


The optional geographic radiation wrapper obtains SpacePy 0.8.0 and its
IRBEM component externally. SpacePy's Triad license agreement and IRBEM's LGPL notices
remain in that distribution. NASA radiation maps are part of the external
provider; this wrapper does not redistribute them. Source and model identities
are recorded in `models/ae8ap8/PROVENANCE.json`.


The optional UTC solar-state component obtains Astropy and its ERFA/IERS
support externally. Astropy, PyERFA and astropy-iers-data retain their BSD
3-Clause notices in those distributions. No dependency source, ephemeris or
Earth-orientation table is copied into this project. NASA OMNI and NOAA GOES
products are caller-supplied inputs, not redistributed datasets.


The optional GOES scientific reader obtains netCDF4-Python (MIT) and NumPy
externally. The external netCDF/HDF5 libraries retain their own notices in
those distributions. No scientific NetCDF product or native dependency is
redistributed in this publication tree.


The aurora adapter references NOAA SWPC's distributed OVATION product and
archived format documentation. It includes no NOAA/JHU model implementation,
forecast payload or upstream plotting code; it does not imply endorsement.


The separate magnetic-only particle application is original MIT code. It cites
published Boris-method descriptions and NIST CODATA 2022/SI constants without
copying numerical implementations or introducing a scientific-code dependency.

The optional GLOW interface is original MIT code, but its external NCAR GLOW
0.981 dependency is governed by the [GLOW academic research license](models/glow/Glowlicense.txt),
which is not MIT and limits use to research, academic and nonprofit purposes
with additional terms. The original agreement is preserved as a notice.
External numerical source, tables and binaries are not redistributed.
The pinned source identity is in [PROVENANCE.json](models/glow/PROVENANCE.json).
The optional CDF reader uses cdflib (MIT) and NumPy (BSD-3-Clause), installed
separately; no DMSP product, optical profile or third-party data is bundled.

The optional OP2010 interface uses separately obtained OvationPyme (LGPL-3.0)
and nasaomnireader (MIT). Their pinned identities and external-file hashes are
in [PROVENANCE.json](models/ovationprime/PROVENANCE.json); the original LGPL
notice is preserved in [EXTERNAL-LGPL-3.0](models/ovationprime/EXTERNAL-LGPL-3.0).
No upstream numerical code, coefficients or dependency packages are bundled.
The optional scientific dependencies retain their licenses in their own
distributions. NASA OMNI CDF inputs are supplied by the caller.

Optional same-UTC column placement uses separately installed AACGM-v2 2.7.1
(MIT). Its numerical library, coefficients and upstream notices are retained
in that external distribution and are not bundled here. The interface returns
coefficient identity without implying that coordinate fitting updates GLOW's
historical transport background.
