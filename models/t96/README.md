# Optional T96 external magnetic field

This Python production component evaluates the T96 external field in GSM axes.
It supplies external-only values; the Rust library can compose them with its
internal field through an explicit GSM frame. It does not include the Earth's
internal field on its own.

## Install and evaluate

From the source distribution root, use Python 3.11 or later:

```sh
python -m pip install -r models/t96/requirements.txt
python -m models.t96 < request.json
```

`request.json` must contain explicit inputs; there are no default drivers:

```json
{
  "drivers": {
    "dynamic_pressure_npa": 2.0,
    "dst_nt": -20.0,
    "imf_by_nt": 2.0,
    "imf_bz_nt": -5.0,
    "dipole_tilt_rad": 0.1
  },
  "positions_gsm_re": [[-5.1, 0.3, 2.8]]
}
```

These example values are prescribed inputs, not observations. The result
contains GSM Bx/By/Bz in nT. Position uses Re = 6371.2 km. Add an internal
model only after transforming both positions and vectors consistently for
the same state. Neither GSM nor dipole tilt can be replaced by an arbitrary
visual rotation.

The wrapper requires positive finite dynamic pressure, Dst in [-100,20] nT,
IMF By/Bz in [-10,10] nT, tilt in [-pi/2,pi/2], and 1 < radius < 60 Re.
These are interface restrictions, not a universal model-accuracy guarantee.
No input is silently clamped or replaced. A numerical singularity produces
an error rather than a fabricated field. Calls through the wrapper serialize
access to the dependency's mutable calculation state. Direct dependency calls
are outside that serialization contract.

## Provenance and validation limits

The external dependency is pinned to the commit in `PROVENANCE.json`.
No upstream model source is redistributed here. The Python distribution
identifies Sheng Tian as copyright holder under MIT; the physical T96 model
is by Nikolai Tsyganenko. Consult both upstream and original model terms when
obtaining or redistributing model implementations. This wrapper's project
code follows the root MIT license.

A historical upstream Python test vector corresponds to the initial port,
not the corrected current implementation. The pinned current value is kept
separate from the published Fortran comparison. At GSM (-5.1,0.3,2.8) Re,
pressure 2 nPa, Dst -87 nT, IMF (By,Bz)=(2,-5) nT, tilt -0.533585131 rad,
the pinned implementation returns approximately
(61.178310419,-1.461195899,-40.449731583) nT. The published single-precision
Fortran vector differs by less than 0.002 nT per component for this one case.
That comparison does not establish global accuracy or storm-time fidelity.

Sources: [NASA model definition](https://ccmc.gsfc.nasa.gov/models/Tsyganenko%20Magnetic%20Field~T96/),
[NASA input interface](https://ccmc.gsfc.nasa.gov/ror/requests/instant/tsyganenko.php),
[pinned upstream comparison](https://github.com/tsssss/geopack/blob/ab7efdc824b6613036648e21c18ee2ea413cf080/geopack/test_geopack1.md).


## Serial worker

`python -m models.t96.stream pressure_npa dst_nt by_nt bz_nt tilt_rad` fixes
one state. It first writes `READY T96 GSM nT`. Each subsequent stdin line
contains three GSM position components in Re; each output line contains three
external field components in nT. Invalid input emits an `ERROR` line and exits
with status 2. Callers must check the handshake, response length and exit
status; never replace a failed response by zero field. Closing the worker
ends that fixed state. The Rust composition API accepts the resulting vectors
after consistent frame and unit conversion.
