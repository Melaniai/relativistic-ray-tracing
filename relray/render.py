import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from .kerr import isco, screen_constants, shadow_curve, trace_screen


def render(output, *, a=0., inclination=75., resolution=500, extent=23., step=.012, outer=25.):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    inc = np.deg2rad(inclination)
    grid = np.linspace(-extent, extent, resolution, endpoint=False)+extent/resolution
    x, y = np.meshgrid(grid, grid)
    rays = trace_screen(x, y, a=a, inclination=inc, outer=outer, step=step)
    hit = rays.status == 3
    r = rays.radius[hit]
    xi, _ = screen_constants(x[hit], y[hit], inc, a)
    omega = 1/(r**1.5+a)
    ut_inv = np.sqrt(np.maximum(0, 1-3/r+2*a/r**1.5))/(1+a/r**1.5)
    g = ut_inv/(1-omega*xi)
    flux = (isco(a)/r)**3*np.maximum(0, 1-np.sqrt(isco(a)/r))*g**4
    image = np.zeros(x.shape)
    image[hit] = flux
    norm = max(float(np.quantile(flux, .995)) if flux.size else 0., 1e-12)
    tone = (np.arcsinh(35*image/norm)/np.arcsinh(35))**.55
    cmap = LinearSegmentedColormap.from_list('disk', ['#020309','#130b27','#542342','#b65337','#ffae62','#fff4d5'])
    rgb = cmap(np.clip(tone,0,1))[...,:3]
    rgb[rays.status == 1] = 0
    rgb[rays.status == 0] = 0
    plt.imsave(output/'accretion_disk.png', rgb, origin='lower')
    fig, axes = plt.subplots(1, 2, figsize=(10,4.6), layout='constrained')
    bounds = [-extent,extent,-extent,extent]
    im = axes[0].imshow(np.where(hit, rays.radius, np.nan), extent=bounds, origin='lower', cmap='magma', vmin=isco(a), vmax=outer)
    fig.colorbar(im, ax=axes[0], label='Emission radius / M', shrink=.8)
    im2 = axes[1].imshow(np.where(hit, rays.order-1, np.nan), extent=bounds, origin='lower', cmap='viridis', vmin=0, vmax=3, interpolation='nearest')
    fig.colorbar(im2, ax=axes[1], label='Equatorial crossings before hit', ticks=[0,1,2,3], shrink=.8)
    sx, sy = shadow_curve(a, inc)
    for ax, title in zip(axes, ['Emission radius', 'Image order proxy']):
        ax.plot(sx, sy, '--', color='white', linewidth=.65, label='Vacuum critical curve')
        ax.set(xlabel=r'$\alpha/M$', ylabel=r'$\beta/M$', title=title, facecolor='#0e1019')
        ax.legend(loc='upper right', fontsize=7)
    fig.suptitle(f'Thin-disk ray tracing | a = {a:.2f}, i = {inclination:.0f}°')
    fig.savefig(output/'screen_diagnostics.png', dpi=180)
    plt.close(fig)
    counts = {name:int(np.count_nonzero(rays.status==i)) for i,name in enumerate(['unresolved','captured','escaped','disk_hit','failed'])}
    metadata = dict(spin=a, inclination_deg=inclination, resolution=resolution, extent=extent, outer_radius=outer,
                    isco=isco(a), step=step, counts=counts, tone_mapping="asinh(35 * flux / q995) / asinh(35), raised to 0.55", max_active_radial_residual=rays.radial_error,
                    max_active_scaled_polar_residual=rays.polar_error)
    (output/'render_config.json').write_text(json.dumps(metadata, indent=2)+'\n')
    np.savez_compressed(output/'screen_data.npz', alpha=x, beta=y, status=rays.status, radius=rays.radius, order=rays.order, flux=image)
    print(json.dumps(metadata, indent=2))
