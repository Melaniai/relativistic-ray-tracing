# Mathematical and numerical notes

## 1. Schwarzschild geometry

Set G = c = M = 1. The metric in Schwarzschild coordinates is

$$ds^2=-(1-2/r)dt^2+(1-2/r)^{-1}dr^2+r^2(d\theta^2+\sin^2\theta\,d\phi^2).$$

For null motion, ds² = 0. Spherical symmetry permits the orbital plane to be chosen as the equatorial plane. Time-translation and rotational symmetry give conserved energy E and angular momentum L. Writing a dot for affine differentiation,

$$E=(1-2/r)\dot t,\qquad L=r^2\dot\phi,$$

$$\dot r^2=E^2-L^2(1-2/r)/r^2.$$

With b = L/E and u = 1/r, the radial equation is

$$ (du/d\phi)^2=b^{-2}-u^2+2u^3. $$

Differentiating and extending by continuity through turning points gives u'' = 3u² − u. At infinity u = 0 and the incoming branch has u' = 1/b. The event conditions are u = 1/2 for capture and u = 0 with negative derivative for escape. For the latter, the deflection angle is phi_exit − pi. The reduced Hamiltonian is H = v²/2 + u²/2 − u³ = 1/(2b²), with v = u'.

The effective potential V(u) = u² − 2u³ has its interior maximum at u = 1/3, with V = 1/27. This yields b_c = sqrt(27). Linearizing the ODE about u = 1/3 gives δu'' = δu, hence exponential growth and decay in orbital azimuth. The unstable fixed point is responsible for amplification of numerical perturbations. A ray exactly on the separatrix is not expected to reach either terminal boundary in finite angle.

## 2. Independent scattering reference

For an escaping trajectory, the outer radial turning point r0 > 3 solves b² = r0²/(1 − 2/r0). Let k = 2/r0 and x = r0/r. The deflection is

$$\alpha=2\int_0^1\frac{dx}{\sqrt{(1-k)-x^2+kx^3}}-\pi.$$

Factor the radicand into (1−x)[(1−k)(1+x)−kx²]. Substitute x = 1−t² to regularize the turning-point endpoint:

$$\alpha=4\int_0^1\frac{dt}{\sqrt{(1-k)(1+x)-kx^2}}-\pi,\qquad x=1-t^2.$$

The implementation uses a high-precision bracketed bisection for r0 and mpmath quadrature at 60 decimal digits. The input is the exact binary64 value used by the ODE solvers, isolating integration error from input rounding as much as possible. The analytic strong-deflection approximation (Bozza 2002) is

$$\alpha=-\log(b/b_c-1)+\log[216(7-4\sqrt{3})]-\pi+o(1).$$

The weak-deflection limit is alpha ~ 4/b. Both limits are tested.

## 3. Numerical methods

Forward Euler uses the current vector field, with first-order global accuracy away from critical points. Classical RK4 combines four stages per step. Velocity Verlet splits the separable reduced Hamiltonian into drift and kick steps and is symplectic in the interior at fixed step. Its interpolated terminal event is not itself a symplectic time step. RK45 and DOP853 use SciPy adaptive Runge–Kutta implementations with a maximum angular step of 0.25. For the fixed-step solvers, terminal events use linear interpolation for Euler and cubic Hermite interpolation for Verlet/RK4. The conservation diagnostic is the maximum absolute residual of the first integral along stored states, including the interpolated endpoint.

The critical benchmark uses unequal solver configurations by design; a more rigorous efficiency comparison would match error budgets or function evaluations, and repeat timings. Convergence slopes at b = 6 are estimated by linear regression on the four finest step sizes. Near the critical boundary, small integration perturbations may change which side of the separatrix the computed trajectory follows, even when conservation residuals appear small. A missing scattering angle means the computed ray was not classified as escaping; it is not an error of zero.

## 4. Kerr geodesics

For dimensionless spin a with |a| < 1, define Δ = r² − 2r + a² and Σ = r² + a² cos²θ. The Kerr line element in Boyer–Lindquist coordinates is

$$ds^2=-(1-2r/\Sigma)dt^2-4ar\sin^2\theta\,dt\,d\phi/\Sigma+\Sigma\,dr^2/\Delta+\Sigma\,d\theta^2+(r^2+a^2+2a^2r\sin^2\theta/\Sigma)\sin^2\theta\,d\phi^2.$$

The outer horizon is r+ = 1 + sqrt(1 − a²). The separated null potentials in units of energy E are

$$R(r)=[r^2+a^2-a\xi]^2-\Delta[(\xi-a)^2+\eta],$$

$$\Theta(\theta)=\eta+a^2\cos^2\theta-\xi^2\cot^2\theta,$$

where ξ = L_z/E and η = Q/E² with Carter constant Q. Mino time is defined by dλ_M = dλ_affine/Σ and rescaled by E; the code traces backward from an observer at infinity with positive step s. It uses u = 1/r and μ = cos θ to avoid an initial infinite radial coordinate. The squared velocities are

$$u_s^2=1+c_2u^2+c_3u^3+c_4u^4,$$

$$\mu_s^2=\eta+(a^2-\eta-\xi^2)\mu^2-a^2\mu^4,$$

with C = a²−aξ, K = (ξ−a)²+η, c2 = 2C−K, c3 = 2K, c4 = C²−a²K. Differentiating gives second-order equations for u and μ, which avoid manually changing the sign of a square root at turning points. The azimuthal derivative for backward tracing is

$$\phi_s=-\left[\frac{\xi}{1-\mu^2}+\frac{a(2u-a\xi u^2)}{1-2u+a^2u^2}\right].$$

The azimuth is needed for individual 3D trajectories but not for an axisymmetric disk. It contains coordinate singularities; the plotted trajectories avoid the polar axis and terminate just outside the horizon.

For observer inclination i and image-plane coordinates (α,β) at infinity,

$$\xi=-\alpha\sin i,\qquad \eta=\beta^2+(\alpha^2-a^2)\cos^2 i.$$

The initial conditions for backward tracing are (u,u_s,μ,μ_s) = (0,1,cos i,β sin i). The vectorized RK4 screen integrator uses a constant per-ray rescaling of s by max(1,sqrt(α²+β²)), making the common step roughly an angular step for Schwarzschild rays. The polar crossing μ = 0 is located with a cubic interpolant and two Newton refinements. Capture and escape are classified by crossing radial boundaries. Unfinished rays at the integration limit remain unresolved, not automatically captured. The diagnostic reports maximum potential residuals among active stored states; it is not a bound on pixel or crossing error.

The analytic critical curve comes from spherical photon orbits satisfying R = R' = 0:

$$\xi(r)=\frac{r^2(r-3)+a^2(r+1)}{a(1-r)},\qquad \eta(r)=\frac{r^3[4a^2-r(r-3)^2]}{a^2(r-1)^2}.$$

The code samples r outside the outer horizon and retains real screen coordinates, joining the positive and negative beta branches. The a = 0 limit is implemented separately as a circle of radius 3√3. The tests compare the integrated vacuum capture map with this analytic critical curve. This is independent of the disk-emission model.

## 5. Disk and radiative approximation

The disk is a stationary, razor-thin, opaque, equatorial surface extending from the ISCO to r = 25M by default. The inner edge is computed for positive angular velocity; negative black-hole spin is therefore counterrotating relative to the disk. In geometric units its circular geodesic angular velocity and inverse time component of the four-velocity are

$$\Omega=\frac{1}{r^{3/2}+a},\qquad (u^t)^{-1}=\frac{\sqrt{1-3/r+2a/r^{3/2}}}{1+a/r^{3/2}}.$$

The observed-to-emitted photon frequency ratio is g = 1/[u^t(1−Ωξ)]. In vacuum Iν/ν³ is invariant, so bolometric intensity transforms by g⁴ after integrating over frequency. This model sets the emitted bolometric intensity proportional to r⁻³(1−sqrt(r_ISCO/r)), a toy radial profile. The resulting flux proxy is mapped to a false-colour palette with a nonlinear tone curve. No absolute radiometric scale is implied. The renderer follows each backward ray to its first crossing within the emitting annulus, or to a terminal radial event; higher-order images can arise from rays that cross the equator outside the disk before reaching it. The crossing count is an image-order proxy, not a rigorous topological label.

## 6. Units and interpretation

Restore physical length and time with GM/c² and GM/c³. For a static Schwarzschild observer at r > 2M, dτ/dt = sqrt(1−2M/r), and a photon emitted by that observer and received at infinity has z = (1−2M/r)^(-1/2) − 1. These static formulas do not describe stationary observers in a general Kerr spacetime. The CLI labels these results separately. The project is intended as a numerical-methods investigation, not an observational black-hole parameter fit.

## 7. Extensions

Independent research directions include matched-cost solver comparisons, high-precision critical classification, adaptive per-ray integration, a physically motivated disk flux profile, finite-distance observer tetrads, and polarized radiative transfer. A useful next experiment is to quantify the classification boundary displacement as a function of step size, rather than only testing a finite set of offsets.
