from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp


def horizon(a):
    if not np.isfinite(a) or abs(a) >= 1:
        raise ValueError("Use subextremal dimensionless spin |a| < 1")
    return 1 + np.sqrt(1-a*a)


def isco(a):
    horizon(a)
    z1 = 1 + np.cbrt(1-a*a)*(np.cbrt(1+a)+np.cbrt(1-a))
    z2 = np.sqrt(3*a*a+z1*z1)
    return float(3+z2-np.sign(a)*np.sqrt((3-z1)*(3+z1+2*z2)))


def screen_constants(alpha, beta, inclination, a):
    if not 0 < inclination < np.pi:
        raise ValueError("Inclination must be strictly between 0 and pi")
    xi = -np.asarray(alpha)*np.sin(inclination)
    eta = np.asarray(beta)**2 + (np.asarray(alpha)**2-a*a)*np.cos(inclination)**2
    return xi, eta


def radial_coefficients(xi, eta, a):
    c = a*a-a*xi
    k = (xi-a)**2+eta
    return 2*c-k, 2*k, c*c-a*a*k


def potentials(u, mu, xi, eta, a):
    p2, p3, p4 = radial_coefficients(xi, eta, a)
    radial = 1 + u*u*(p2+u*(p3+u*p4))
    polar = eta + mu*mu*(a*a-eta-xi*xi-a*a*mu*mu)
    return radial, polar


def shadow_curve(a, inclination, samples=40000):
    horizon(a)
    if not 0 < inclination < np.pi:
        raise ValueError("Invalid inclination")
    if abs(a) < 1e-7:
        t = np.linspace(0, 2*np.pi, 1000)
        return 3*np.sqrt(3)*np.cos(t), 3*np.sqrt(3)*np.sin(t)
    r = np.linspace(horizon(a)+1e-7, 4.1, samples)
    xi = (r*r*(r-3)+a*a*(r+1))/(a*(1-r))
    eta = r**3*(4*a*a-r*(r-3)**2)/(a*a*(r-1)**2)
    alpha = -xi/np.sin(inclination)
    beta2 = eta+a*a*np.cos(inclination)**2-xi*xi/np.tan(inclination)**2
    valid = beta2 >= 0
    alpha, beta = alpha[valid], np.sqrt(beta2[valid])
    return np.r_[alpha, alpha[::-1], alpha[:1]], np.r_[beta, -beta[::-1], beta[:1]]


@dataclass(frozen=True)
class Screen:
    alpha: np.ndarray
    beta: np.ndarray
    status: np.ndarray
    radius: np.ndarray
    order: np.ndarray
    radial_error: float
    polar_error: float


def trace_screen(alpha, beta, *, a=0., inclination=np.deg2rad(70), disk=True,
                 outer=25., step=0.012, max_angle=40.):
    cap = 1/horizon(a)
    inner = isco(a)
    if disk and abs(inclination-np.pi/2)<1e-10:
        raise ValueError("Exactly edge-on razor-thin disk is degenerate; use a nearby inclination")
    if outer <= inner or step <= 0 or max_angle <= 0:
        raise ValueError("Invalid disk or integration limits")
    alpha, beta = np.broadcast_arrays(np.asarray(alpha, float), np.asarray(beta, float))
    shape = alpha.shape
    x, y = alpha.ravel(), beta.ravel()
    xi, eta = screen_constants(x, y, inclination, a)
    p2, p3, p4 = radial_coefficients(xi, eta, a)
    z2 = a*a-eta-xi*xi
    scale = np.maximum(1., np.hypot(x, y))
    u = np.zeros(x.size)
    w = np.ones(x.size)
    mu = np.full(x.size, np.cos(inclination))
    z = y*np.sin(inclination)
    status = np.zeros(x.size, np.int8)
    crossings = np.zeros(x.size, np.int16)
    hit_radius = np.full(x.size, np.nan)
    active = np.arange(x.size)
    err_r = err_m = 0.
    for iteration in range(int(np.ceil(max_angle/step))):
        if not active.size:
            break
        j = active
        h = min(step, max_angle-iteration*step)/scale[j]
        U, W, V, Z = u[j], w[j], mu[j], z[j]
        c2, c3, c4, d2 = p2[j], p3[j], p4[j], z2[j]
        def acc_r(q):
            return q*(c2+q*(1.5*c3+2*c4*q))
        def acc_m(q):
            return q*(d2-2*a*a*q*q)
        h2 = h/2
        k1, l1 = acc_r(U), acc_m(V)
        u2, w2, m2, z2s = U+h2*W, W+h2*k1, V+h2*Z, Z+h2*l1
        k2, l2 = acc_r(u2), acc_m(m2)
        u3, w3, m3, z3 = U+h2*w2, W+h2*k2, V+h2*z2s, Z+h2*l2
        k3, l3 = acc_r(u3), acc_m(m3)
        u4, w4, m4, z4 = U+h*w3, W+h*k3, V+h*z3, Z+h*l3
        k4, l4 = acc_r(u4), acc_m(m4)
        un = U+h*(W+2*w2+2*w3+w4)/6
        wn = W+h*(k1+2*k2+2*k3+k4)/6
        mn = V+h*(Z+2*z2s+2*z3+z4)/6
        zn = Z+h*(l1+2*l2+2*l3+l4)/6
        if disk:
            cross = (V*mn <= 0) & (V != mn)
            ix = np.flatnonzero(cross)
            if ix.size:
                s = np.clip(V[ix]/(V[ix]-mn[ix]), 0, 1)
                for _ in range(2):
                    value = ((2*s**3-3*s*s+1)*V[ix]+(s**3-2*s*s+s)*h[ix]*Z[ix]
                             +(-2*s**3+3*s*s)*mn[ix]+(s**3-s*s)*h[ix]*zn[ix])
                    derivative = ((6*s*s-6*s)*V[ix]+(3*s*s-4*s+1)*h[ix]*Z[ix]
                                  +(-6*s*s+6*s)*mn[ix]+(3*s*s-2*s)*h[ix]*zn[ix])
                    correction = np.divide(value, derivative, out=np.zeros_like(s), where=np.abs(derivative)>1e-15)
                    s = np.clip(s-correction, 0, 1)
                uc = ((2*s**3-3*s*s+1)*U[ix] + (s**3-2*s*s+s)*h[ix]*W[ix]
                      +(-2*s**3+3*s*s)*un[ix]+(s**3-s*s)*h[ix]*wn[ix])
                valid = (uc >= 1/outer) & (uc <= 1/inner)
                hit = ix[valid]
                status[j[hit]] = 3
                hit_radius[j[hit]] = 1/uc[valid]
                crossings[j[ix]] += 1
        unfinished = status[j] == 0
        status[j[unfinished & (un >= cap)]] = 1
        status[j[unfinished & (un <= 0)]] = 2
        bad = ~(np.isfinite(un)&np.isfinite(wn)&np.isfinite(mn)&np.isfinite(zn))
        status[j[bad]] = 4
        u[j], w[j], mu[j], z[j] = un, wn, mn, zn
        keep = status[j] == 0
        if np.any(keep):
            q, v = un[keep], mn[keep]
            rr = 1+q*q*(c2[keep]+q*(c3[keep]+q*c4[keep]))
            pp = eta[j[keep]]+v*v*(d2[keep]-a*a*v*v)
            err_r = max(err_r, float(np.max(np.abs(wn[keep]**2-rr))))
            err_m = max(err_m, float(np.max(np.abs(zn[keep]**2-pp)/(1+x[j[keep]]**2+y[j[keep]]**2))))
        active = j[keep]
    return Screen(alpha, beta, status.reshape(shape), hit_radius.reshape(shape),
                  crossings.reshape(shape), err_r, err_m)


def trajectory(alpha, beta, *, a=0., inclination=np.deg2rad(70), max_mino=40.):
    xi, eta = screen_constants(alpha, beta, inclination, a)
    p2, p3, p4 = radial_coefficients(xi, eta, a)
    d2 = a*a-eta-xi*xi
    def rhs(s, y):
        u, w, mu, z, phi = y
        delta = 1-2*u+a*a*u*u
        az = -(xi/max(1e-12, 1-mu*mu)+a*(2*u-a*xi*u*u)/delta)
        return [w, u*(p2+u*(1.5*p3+2*p4*u)), z, mu*(d2-2*a*a*mu*mu), az]
    def capture(s, y):
        return y[0]-1/(horizon(a)+0.02)
    def escape(s, y):
        return y[0]
    capture.terminal, capture.direction = True, 1
    escape.terminal, escape.direction = True, -1
    return solve_ivp(rhs, (0, max_mino), [0,1,np.cos(inclination),beta*np.sin(inclination),0],
                     method="DOP853", rtol=1e-10, atol=1e-12, max_step=.02, events=(capture,escape))
