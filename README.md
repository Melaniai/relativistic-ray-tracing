# Relativistic ray tracing

# Relativistic Ray Tracing

Numerical investigation of null geodesics, gravitational lensing,
and critical photon dynamics in Schwarzschild and Kerr spacetimes.
The framework implements relativistic ray tracing, Hamiltonian
dynamics, high-precision reference quadrature, and systematic
numerical convergence analysis.

<table>
  <tr>
    <td align="center">
      <img src="results/schwarzschild/accretion_disk.png" width="100%">
      <br>
      <b>Schwarzschild spacetime</b>
      <br>
      Spin a = 0.0
    </td>
    <td align="center">
      <img src="results/kerr/accretion_disk.png" width="100%">
      <br>
      <b>Kerr spacetime</b>
      <br>
      Spin a = 0.9
    </td>
  </tr>
</table>

<p align="center">
  <i>Numerically integrated null geodesics at an observer
  inclination of 75°. Each image consists of 360,000 rays.
  Illustrative emissivity and false-colour rendering.</i>
</p>

## Research question

How does numerical integration error affect photon capture classification and scattering-angle accuracy near the unstable Schwarzschild photon sphere? How accurately can the same conserved-potential formulation reproduce the spin-dependent Kerr critical curve?

## Reproduction

Python 3.12 or 3.13 is recommended. From the repository root:

```sh
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m relray experiments
python -m relray render --spin 0 --inclination 75 --resolution 600 --output results/schwarzschild
python -m relray render --spin 0.9 --inclination 75 --resolution 600 --output results/kerr
python -m relray scales --mass 10 --spin 0.9 --radius 10
```

All experiments are deterministic. Wall-clock timings are machine-dependent. The raw pixel arrays are saved in `screen_data.npz` locally and ignored by Git; the committed images and JSON diagnostics are reproducible from the commands above. Increase the render resolution or reduce `--step` to investigate discretization error. Use distinct `--output` directories to avoid overwriting existing results.

## Mathematical model

In units G = c = M = 1, Schwarzschild equatorial null geodesics satisfy

$$u''+u=3u^2,\qquad u(0)=0,\qquad u'(0)=1/b,$$

where $u=1/r$, $b=L/E>0$, and derivatives are with respect to orbital azimuth. The first integral is $u'^2+u^2-2u^3=b^{-2}$. The unstable photon sphere lies at $r=3$ and the capture boundary is $b_c=3\sqrt{3}$. Escaping trajectories have deflection $\alpha=\phi_{\rm exit}-\pi$.

The Kerr implementation uses reciprocal radius, cosine of polar angle, and normalized Mino time. Radial and polar second-order equations allow continuous integration through turning points without explicit sign switching. Each observer pixel has its own conserved impact parameters, and the renderer traces the ray until capture, escape or intersection with an opaque equatorial disk. See [derivations and conventions](docs/mathematics.md).

## Numerical experiments

Five integrator configurations are compared at 22 impact parameters on both sides of the critical value, spanning relative offsets from $10^{-2}$ to $10^{-12}$. Reference angles use 60-decimal-digit quadrature evaluated at the exact binary64 input value. The comparison is configuration-specific, not a universal ranking of algorithms.

| Method | Correct classifications / 22 | Observed convergence slope at b = 6 |
|---|---:|---:|
| Euler (h = 0.005) | 12 | 1.027 |
| Velocity Verlet (h = 0.01) | 15 | 2.000 |
| Classical RK4 (h = 0.01) | 20 | 4.129 |
| RK45 (rtol = 1e-10) | 21 | — |
| DOP853 (rtol = 1e-12) | 22 | — |

The convergence slopes come from a separate fixed-step sweep. The fitted slope of deflection versus negative log relative impact offset is 0.999981, consistent with the leading analytic strong-deflection term. On a 101 × 101 Schwarzschild vacuum screen, every point more than 0.03M from the analytic shadow boundary was classified correctly. This is a finite-grid validation, not a guarantee of numerical accuracy at arbitrarily small impact offsets.

![Critical scattering error](results/critical_error.png)
![Convergence](results/convergence.png)
![Strong deflection](results/strong_deflection.png)
![Photon trajectories](results/photon_orbits.png)

## Kerr spacetime

![Kerr disk](results/kerr/accretion_disk.png)

*Spin a = 0.9, inclination 75°. The disk follows positive-angular-velocity equatorial circular orbits outside its ISCO. Each pixel is traced numerically; the emissivity and colour map are illustrative.*

![Kerr critical curves](results/kerr_shadows.png)
![Screen diagnostics](results/kerr/screen_diagnostics.png)
![Inclined photon trajectories](results/kerr_3d_trajectories.png)

The tests compare numerical vacuum capture maps with independent analytic spherical-photon-orbit critical curves for spins 0, ±0.9 and 0.99; test spin-reflection symmetry; and compare disk-hit radii under step refinement. The two included renders each use 360,000 rays with no unresolved or failed rays in those particular configurations.

## Repository structure

```text
relray/
    schwarzschild.py    Orbital ODE, five integrators, high-precision quadrature
    kerr.py             Separated geodesic equations, screen tracing, critical curves
    render.py           Thin-disk emission, redshift, image diagnostics
    experiments.py      Reproducible benchmarks and figures
    physical.py         SI scales, Schwarzschild static clock and redshift
    __main__.py         Command-line interface
tests/                  Automated numerical and physics validation
docs/mathematics.md     Derivations, numerical design, limitations
results/                Generated figures, CSV and JSON files
.github/workflows/      Continuous integration configuration
```

## Limitations

- Vacuum Kerr/Schwarzschild background, asymptotic observer, test photons and a stationary razor-thin opaque disk. No GRMHD, plasma, absorption model, scattering, polarization, physical spectrum or observational calibration.
- The disk uses a Newtonian-inspired radial emissivity with a relativistic redshift factor, not a full Novikov–Thorne disk or a radiative-transfer solution. Colours are illustrative; each image is tone-mapped separately, so visual brightness is not an absolute cross-spin comparison.
- Screen integration uses fixed-step vectorized RK4 and interpolated equatorial crossings; very fine critical curves and high-order photon rings are resolution-dependent. The maximum angular integration budget can leave near-critical rays unresolved. The solver rejects exactly edge-on disk views and extremal spins.
- Individual 3D trajectories use Boyer–Lindquist coordinate embeddings, not Euclidean physical distances; near the coordinate horizon they are stopped at r = r+ + 0.02M. Azimuthal integration is not intended for axis-crossing trajectories.
- High precision is used for the independent scattering reference, not for the full ray tracer. Numerical methods and tolerances are deliberately not matched by computational cost. Timings are illustrative.
- The initial implementation and documentation were developed with AI assistance. Results are computational reproductions in simplified models, not novel physical discoveries or independent observational evidence.

## References

- V. Bozza (2002), [Gravitational lensing in the strong field limit](https://arxiv.org/abs/gr-qc/0208075), *Physical Review D* 66, 103001.
- G. S. Bisnovatyi-Kogan and O. Y. Tsupko (2017), [Gravitational Lensing in Presence of Plasma: Strong Lens Systems, Black Hole Lensing and Shadow](https://doi.org/10.3390/universe3030057), *Universe* 3, 57 (vacuum limit).
- [Rotating gravitational lenses: a kinematic approach](https://academic.oup.com/mnras/article/444/3/2470/1063426), *MNRAS* 444, 2470 (2014), Kerr separated geodesic equations.
- J. M. Bardeen, W. H. Press and S. A. Teukolsky (1972), [Rotating black holes: locally nonrotating frames, energy extraction, and scalar synchrotron radiation](https://doi.org/10.1086/151796), *ApJ* 178, 347.
