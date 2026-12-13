from dataclasses import dataclass
from math import ceil, log, pi, sqrt
from time import perf_counter

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

B_CRIT = 3 * sqrt(3)


@dataclass(frozen=True)
class Orbit:
    phi: np.ndarray
    u: np.ndarray
    v: np.ndarray
    status: str
    evaluations: int
    seconds: float
    impact: float

    @property
    def deflection(self):
        return float(self.phi[-1] - pi) if self.status == "escape" else np.nan

    @property
    def invariant_error(self):
        return float(np.max(np.abs(self.v**2 + self.u**2 - 2*self.u**3 - self.impact**-2)))


def force(u):
    return 3*u*u - u


def rhs(phi, y):
    u, v = y
    return np.array([v, force(u)])


def _escape(phi, y):
    return y[0]


def _capture(phi, y):
    return y[0] - 0.5


_escape.direction = -1
_escape.terminal = True
_capture.direction = 1
_capture.terminal = True


def integrate(b, method="DOP853", *, h=0.01, rtol=1e-10, atol=1e-12, max_phi=60.0):
    if not np.isfinite(b) or b <= 0 or h <= 0 or max_phi <= 0:
        raise ValueError("Positive finite impact, step and integration limit required")
    start = perf_counter()
    y = np.array([0., 1/b])
    if method in {"RK45", "DOP853"}:
        sol = solve_ivp(rhs, (0, max_phi), y, method=method, rtol=rtol, atol=atol,
                        events=(_escape, _capture), max_step=0.25)
        status = "escape" if sol.t_events[0].size else "capture" if sol.t_events[1].size else "unresolved"
        if not sol.success:
            status = "failed"
        return Orbit(sol.t, *sol.y, status, sol.nfev, perf_counter()-start, b)
    if method not in {"Euler", "RK4", "Verlet"}:
        raise ValueError(f"Unknown method: {method}")
    times, states = [0.], [y.copy()]
    status, nfev = "unresolved", 0
    for _ in range(ceil(max_phi/h)):
        t = times[-1]
        step = min(h, max_phi-t)
        if step <= 0:
            break
        u, v = y
        if method == "Euler":
            new = y + step*rhs(t, y)
            nfev += 1
        elif method == "Verlet":
            half = v + 0.5*step*force(u)
            unew = u + step*half
            new = np.array([unew, half + 0.5*step*force(unew)])
            nfev += 2
        else:
            k1 = rhs(t, y)
            k2 = rhs(t+step/2, y+step*k1/2)
            k3 = rhs(t+step/2, y+step*k2/2)
            k4 = rhs(t+step, y+step*k3)
            new = y + step*(k1+2*k2+2*k3+k4)/6
            nfev += 4
        boundary = 0.5 if new[0] >= 0.5 else 0.0 if new[0] <= 0 else None
        if boundary is not None:
            un, vn = new
            def position(s):
                return (2*s**3-3*s**2+1)*u + (s**3-2*s**2+s)*step*v + (-2*s**3+3*s**2)*un + (s**3-s**2)*step*vn
            if method == "Euler":
                fraction = (boundary-u)/(un-u)
                speed = v + fraction*(vn-v)
            else:
                fraction = brentq(lambda s: position(s)-boundary, 0, 1, xtol=1e-14)
                s = fraction
                speed = ((6*s*s-6*s)*u + (3*s*s-4*s+1)*step*v + (-6*s*s+6*s)*un + (3*s*s-2*s)*step*vn)/step
            times.append(t + step*fraction)
            states.append(np.array([boundary, speed]))
            status = "capture" if boundary else "escape"
            break
        y = new
        times.append(t+step)
        states.append(y.copy())
    arr = np.array(states)
    return Orbit(np.array(times), arr[:,0], arr[:,1], status, nfev, perf_counter()-start, b)


def reference_deflection(b, digits=60):
    with mp.workdps(digits):
        b = mp.mpf(b)
        if b <= 3*mp.sqrt(3):
            raise ValueError("Scattering reference requires b > b_critical")
        lo, hi = mp.mpf(3), b
        for _ in range(int(digits*3.5)+15):
            r = (lo+hi)/2
            if r*r/(1-2/r) < b*b:
                lo = r
            else:
                hi = r
        r = (lo+hi)/2
        k = 2/r
        def f(t):
            x = 1-t*t
            return 1/mp.sqrt((1-k)*(1+x)-k*x*x)
        return +(4*mp.quad(f, [0, mp.mpf('.01'), mp.mpf('.1'), 1])-mp.pi)


def strong_deflection(b):
    return -log(b/B_CRIT-1) + log(216*(7-4*sqrt(3))) - pi
