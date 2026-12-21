"""Magnetic-only relativistic test-particle stepping, outside the Rust library.

States use one fixed inertial Cartesian frame and SI units. E is explicitly
zero; the caller supplies a static B(x) and owns scheduling and boundaries.
"""
from dataclasses import dataclass
import math
import numbers

C = 299792458.0
ELEMENTARY_CHARGE_C = 1.602176634e-19
ELECTRON_MASS_KG = 9.1093837139e-31
PROTON_MASS_KG = 1.67262192595e-27


def _number(value):
    if isinstance(value,bool) or not isinstance(value,numbers.Real) or not math.isfinite(value):
        raise ValueError('require a finite real number')
    return float(value)


def _vector(value):
    values=tuple(_number(x) for x in value)
    if len(values)!=3:raise ValueError('require three Cartesian components')
    return values


def _cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])


@dataclass(frozen=True)
class Particle:
    mass_kg: float
    charge_c: float

    def __post_init__(self):
        if _number(self.mass_kg)<=0:raise ValueError('mass must be positive in kg')
        _number(self.charge_c)


@dataclass(frozen=True)
class State:
    time_s: float
    position_m: tuple
    momentum_kg_m_s: tuple

    def __post_init__(self):
        _number(self.time_s)
        object.__setattr__(self,'position_m',_vector(self.position_m))
        object.__setattr__(self,'momentum_kg_m_s',_vector(self.momentum_kg_m_s))


def gamma(particle,momentum):
    p=_vector(momentum)
    result=math.hypot(1.0,*(v/(particle.mass_kg*C) for v in p))
    if not math.isfinite(result):raise ValueError('momentum/mass ratio exceeds supported arithmetic')
    return result


def velocity(particle,momentum):
    p=_vector(momentum);g=gamma(particle,p)
    result=tuple(v/(particle.mass_kg*g) for v in p)
    if math.hypot(*result)>=C:raise ValueError('velocity rounds to or exceeds c')
    return result


def kinetic_energy_ev(particle,momentum):
    """Stable low-energy evaluation of (gamma-1) m c^2, in eV."""
    p=_vector(momentum);g=gamma(particle,p)
    u2=sum((v/(particle.mass_kg*C))**2 for v in p)
    result=u2/(g+1)*particle.mass_kg*C*C/ELEMENTARY_CHARGE_C
    if not math.isfinite(result):raise ValueError('kinetic energy exceeds supported arithmetic')
    return result


def momentum_from_energy(particle,energy_ev,direction):
    energy_ev=_number(energy_ev);direction=_vector(direction)
    length=math.hypot(*direction)
    if energy_ev<0 or length==0:raise ValueError('require nonnegative energy and nonzero direction')
    k=energy_ev*ELEMENTARY_CHARGE_C/(particle.mass_kg*C*C)
    magnitude=particle.mass_kg*C*math.sqrt(k*(k+2))
    return _vector(magnitude*v/length for v in direction)


def magnetic_push(state,particle,dt_s,field_t,*,max_rotation_rad=0.05):
    """Synchronized drift / relativistic Boris rotation / drift, second order.

    field_t(x_m) must return static B in tesla in the same inertial frame.
    This is a magnetic-only initial-value calculation, not particle transport
    or a measured trajectory. The rotation cap is a resolution policy, not a
    certified trajectory-error bound. Provider/domain errors propagate.
    """
    dt_s=_number(dt_s);cap=_number(max_rotation_rad)
    if dt_s<=0 or not 0<cap<=.25:raise ValueError('require positive dt and rotation cap in (0,0.25] rad')
    if state.time_s+dt_s<=state.time_s:raise ValueError('time step does not advance the clock')
    v0=velocity(particle,state.momentum_kg_m_s)
    half=_vector(x+.5*dt_s*v for x,v in zip(state.position_m,v0))
    b=_vector(field_t(half));g=gamma(particle,state.momentum_kg_m_s)
    factor=particle.charge_c*dt_s/(2*particle.mass_kg*g)
    rotation=_vector(factor*v for v in b)
    if 2*math.hypot(*rotation)>cap:raise ValueError('gyro-angle resolution cap exceeded; reduce dt')
    denom=1+sum(t*t for t in rotation);s=tuple(2*t/denom for t in rotation)
    cross=_cross(state.momentum_kg_m_s,rotation)
    prime=tuple(p+v for p,v in zip(state.momentum_kg_m_s,cross))
    correction=_cross(prime,s)
    momentum=_vector(p+v for p,v in zip(state.momentum_kg_m_s,correction))
    v1=velocity(particle,momentum)
    position=_vector(x+.5*dt_s*v for x,v in zip(half,v1))
    return State(state.time_s+dt_s,position,momentum)
