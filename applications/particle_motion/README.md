# Magnetic-only relativistic test-particle application

This is a downstream consumer of a caller-supplied environment field, separate
from the Rust SpaceEnv library. State integration, initial conditions,
scheduling, event handling and model suitability remain application concerns.
The code uses only the Python standard library and follows the root MIT license.

```python
from applications.particle_motion import (
    Particle, State, PROTON_MASS_KG, ELEMENTARY_CHARGE_C,
    momentum_from_energy, magnetic_push,
)
particle = Particle(PROTON_MASS_KG, ELEMENTARY_CHARGE_C)
state = State(0.0, (0.0, 0.0, 0.0),
              momentum_from_energy(particle, 1e6, (1.0, 0.0, 0.5)))
state = magnetic_push(state, particle, 1e-6,
                      lambda position_m: (0.0, 0.0, 3e-5))
```

## Equations, frame and units

The application integrates `dx/dt = p/(m gamma)` and `dp/dt = q v cross B`,
with `gamma = sqrt(1 + |p/(m c)|^2)`. **E is explicitly zero**. This API does
not accept an electric field, model self-consistent plasma feedback, solve
Maxwell's equations, reconstruct a flux distribution, compute collisions,
radiation losses, precipitation emissions or infer observed particle tracks.

Use one fixed inertial Cartesian frame throughout. Inputs are position in m,
momentum in kg m/s, rest mass in kg, charge in C and time step in s. The callback
returns a **static** magnetic field in T at the supplied position. A field in
nT must be converted by the caller. Rotating-frame velocities must not be
silently inserted into these equations. An Earth application may freeze axes
aligned with ECEF at a specified initial epoch, but must explicitly identify
that frozen-field approximation and not describe later coordinates as current
Earth-fixed coordinates.

`State` positions and momenta describe the **same time**. A step drifts by half
a step with the old velocity, samples B at that position, applies a
relativistic Boris momentum rotation, then drifts by half a step with the new
velocity. This synchronized second-order splitting is not an API for
half-staggered input momenta. Charge sign determines gyration sense; it is not
selected by drawing conventions.

The default gyro-angle resolution policy requires `abs(q) B dt/(m gamma)` at
the sampled position to be at most 0.05 rad. A caller may set a positive cap
up to 0.25 rad; larger steps are rejected, not silently accepted. This is not
a certified local or global trajectory-error bound. Resolve spatial field
variation and independently check convergence as well. Callback/domain errors
propagate without filling zero fields. The caller owns termination boundaries.

The mass and charge constants follow CODATA 2022/SI. `momentum_from_energy`
accepts nonnegative kinetic energy in eV and an explicit nonzero direction.
`kinetic_energy_ev` avoids subtracting nearly equal gamma and one at low energy.
`velocity` rejects unsupported arithmetic that rounds to or exceeds c.

## Verification and interpretation

Local checks use analytic uniform-field relativistic helices for both charge
signs, gyro-radius, kinetic energy, free motion and second-order step refinement.
They also check invalid fields, angle-cap rejection and provider-error
propagation. Independent DOP853 references are used in the downstream local
report application for selected nonuniform-field intervals. These are checks
of the integrator, not validation of a geomagnetic model or real particle
population. No analytic trajectory is used as a substitute for the actual
environment callback in the nonuniform-field calculation.

Energy preservation in a magnetic-only calculation does not prove phase or
position accuracy. A difference between two time steps is convergence evidence,
not a rigorous global error bound. Any displayed playback must retain physical
sample times, disclose its playback rate and avoid enlarging gyro-radii inside
a supposedly common physical coordinate system. A separate local camera is
appropriate for resolving a small computed helix.

## References

- [Relativistic integrator discussion, Higuera and Cary (2017)](https://arxiv.org/abs/1701.05605)
- [PlasmaPy relativistic Boris integrator documentation](https://docs.plasmapy.org/en/latest/api/plasmapy.simulation.particle_integrators.RelativisticBorisIntegrator.html)
- [NIST CODATA 2022 constants](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)

These references describe numerical methods and constants. This application
is original code and does not copy or require their implementations.
