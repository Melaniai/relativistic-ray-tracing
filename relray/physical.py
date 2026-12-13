from math import sqrt
from .kerr import horizon, isco

G = 6.67430e-11
C = 299792458.0
M_SUN = 1.98847e30


def physical_scales(mass_solar, a=0., static_radius=10.):
    if mass_solar <= 0 or static_radius <= 2:
        raise ValueError('Positive mass and Schwarzschild static radius > 2M required')
    length = G*mass_solar*M_SUN/C**2
    lapse = sqrt(1-2/static_radius)
    return dict(mass_solar=mass_solar, gravitational_radius_km=length/1000,
                gravitational_time_seconds=length/C, spin=a, outer_horizon_km=horizon(a)*length/1000,
                equatorial_positive_angular_velocity_isco_km=isco(a)*length/1000,
                schwarzschild_photon_sphere_km=3*length/1000,
                schwarzschild_critical_impact_km=3*sqrt(3)*length/1000,
                schwarzschild_static_radius_in_M=static_radius,
                schwarzschild_static_clock_rate=lapse,
                schwarzschild_static_emitter_redshift=1/lapse-1)
