import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import linregress

from .schwarzschild import B_CRIT, integrate, reference_deflection, strong_deflection
from .kerr import shadow_curve, trace_screen, trajectory


def write_csv(path, rows):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run(output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    rows = []
    epsilons = np.logspace(-2,-12,11)
    settings = [('Euler', .005, 1e-10), ('Verlet', .01, 1e-10), ('RK4', .01, 1e-10), ('RK45', .01, 1e-10), ('DOP853', .01, 1e-12)]
    for eps in epsilons:
        for side in (-1,1):
            b = B_CRIT*(1+side*eps)
            ref = float(reference_deflection(float(b))) if side > 0 else np.nan
            for method, h, tol in settings:
                ray = integrate(b, method, h=h, rtol=tol, atol=tol*.01)
                truth = 'escape' if side > 0 else 'capture'
                rows.append(dict(method=method, relative_offset=side*eps, impact=b, expected=truth, status=ray.status,
                                 correct=ray.status==truth, deflection=ray.deflection, reference=ref,
                                 absolute_error=abs(ray.deflection-ref), invariant_error=ray.invariant_error,
                                 evaluations=ray.evaluations, seconds=ray.seconds))
    write_csv(output/'critical_benchmark.csv', rows)
    fig, ax = plt.subplots(figsize=(8,5), layout='constrained')
    for method, _, _ in settings:
        rr = [r for r in rows if r['method']==method and r['relative_offset']>0]
        ax.loglog([r['relative_offset'] for r in rr], [max(r['absolute_error'],1e-16) if np.isfinite(r['absolute_error']) else np.nan for r in rr], 'o-', label=method)
    ax.set(xlabel=r'$(b-b_c)/b_c$', ylabel='Absolute deflection error / rad', title='Near-critical scattering: error amplification')
    ax.grid(alpha=.25, which='both'); ax.legend(); fig.savefig(output/'critical_error.png', dpi=180); plt.close(fig)
    fig, ax = plt.subplots(figsize=(8,5), layout='constrained')
    ref = np.array([float(reference_deflection(float(B_CRIT*(1+e)))) for e in epsilons])
    theory = np.array([strong_deflection(B_CRIT*(1+e)) for e in epsilons])
    ax.semilogx(epsilons,ref,'o',label='60-digit quadrature (float input)')
    ax.semilogx(epsilons,theory,'--',label='Strong-deflection asymptote')
    ax.set(xlabel=r'$(b-b_c)/b_c$',ylabel='Deflection / rad',title='Logarithmic divergence near the photon sphere')
    ax.grid(alpha=.25); ax.legend(); fig.savefig(output/'strong_deflection.png',dpi=180); plt.close(fig)
    convergence = []
    b = 6.
    ref6 = float(reference_deflection(b))
    for method in ('Euler','Verlet','RK4'):
        for h in (.08,.04,.02,.01,.005):
            ray = integrate(b,method,h=h)
            convergence.append(dict(method=method,step=h,error=abs(ray.deflection-ref6),invariant_error=ray.invariant_error,evaluations=ray.evaluations,seconds=ray.seconds))
    write_csv(output/'convergence.csv',convergence)
    fig,ax=plt.subplots(figsize=(7,5),layout='constrained')
    rates={}
    for method in ('Euler','Verlet','RK4'):
        rr=[r for r in convergence if r['method']==method]
        h=np.array([r['step'] for r in rr]); error=np.array([r['error'] for r in rr])
        rates[method]=float(linregress(np.log(h[-4:]),np.log(error[-4:])).slope)
        ax.loglog(h,error,'o-',label=f'{method}: slope {rates[method]:.2f}')
    ax.set(xlabel='Angular step / rad',ylabel='Absolute deflection error / rad',title='Fixed-step convergence at b = 6M'); ax.legend(); ax.grid(alpha=.25,which='both'); fig.savefig(output/'convergence.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,7),layout='constrained')
    for b in (4.8,5.15,B_CRIT*1.00001,5.3,6.,8.):
        ray=integrate(b,rtol=1e-12,atol=1e-14)
        r=np.divide(1,ray.u,out=np.full_like(ray.u,np.inf),where=ray.u>0)
        valid=r<20
        ax.plot(r[valid]*np.cos(ray.phi[valid]),r[valid]*np.sin(ray.phi[valid]),label=f'b = {b:.5f} ({ray.status})')
    ax.add_patch(plt.Circle((0,0),2,color='black',label='Horizon'))
    ax.add_patch(plt.Circle((0,0),3,fill=False,ls='--',color='gray',label='Photon sphere'))
    ax.set(xlim=(-13,13),ylim=(-13,13),aspect='equal',xlabel='x / M',ylabel='y / M',title='Schwarzschild null geodesics'); ax.legend(fontsize=7); fig.savefig(output/'photon_orbits.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,6),layout='constrained')
    for a in (0.,.5,.9,.99):
        x,y=shadow_curve(a,np.deg2rad(75)); ax.plot(x,y,label=f'a = {a}')
    ax.set(aspect='equal',xlabel=r'$\alpha/M$',ylabel=r'$\beta/M$',title='Kerr vacuum critical curves (inclination 75°)'); ax.legend(); ax.grid(alpha=.2); fig.savefig(output/'kerr_shadows.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,7),layout='constrained')
    for a in (-.9,0.,.9):
        sol=trajectory(2.5,0.,a=a,inclination=np.pi/2)
        u=sol.y[0]; valid=(u>1/15)
        r=1/u[valid]; p=sol.y[4,valid]
        ax.plot(r*np.cos(p),r*np.sin(p),label=f'a = {a:+.1f}')
    ax.add_patch(plt.Circle((0,0),2,fill=False,ls=':',color='gray',label='Schwarzschild horizon'))
    ax.set(aspect='equal',xlim=(-10,10),ylim=(-10,10),xlabel='r cos(phi) / M',ylabel='r sin(phi) / M',title='Spin-dependent equatorial photon trajectories'); ax.legend(); fig.savefig(output/'spin_trajectories.png',dpi=180); plt.close(fig)
    fig=plt.figure(figsize=(8,7),layout='constrained'); ax=fig.add_subplot(111,projection='3d')
    for alpha,beta in ((-4.,2.),(4.,2.),(6.,-2.),(2.,-3.)):
        sol=trajectory(alpha,beta,a=.9,inclination=np.deg2rad(70))
        u=sol.y[0]; valid=u>1/15
        r=1/u[valid]; p=sol.y[4,valid]; mu=np.clip(sol.y[2,valid],-1,1)
        sinth=np.sqrt(1-mu*mu)
        ax.plot(r*sinth*np.cos(p),r*sinth*np.sin(p),r*mu,label=f'({alpha:g}, {beta:g})')
    t=np.linspace(0,2*np.pi,100); ax.plot(6*np.cos(t),6*np.sin(t),np.zeros_like(t),':',color='gray',label='r = 6 equator')
    ax.set(xlim=(-12,12),ylim=(-12,12),zlim=(-12,12),xlabel='x / M',ylabel='y / M',zlabel='z / M',title='Inclined Kerr null geodesics (coordinate embedding)'); ax.set_box_aspect((1,1,1)); ax.legend(); fig.savefig(output/'kerr_3d_trajectories.png',dpi=180); plt.close(fig)
    classification={method:sum(r['correct'] for r in rows if r['method']==method) for method,_,_ in settings}
    grid=np.linspace(-6,6,101); x,y=np.meshgrid(grid,grid)
    scr=trace_screen(x,y,disk=False,a=0.,step=.012)
    outside_margin=np.abs(np.hypot(x,y)-B_CRIT)>.03
    accuracy=float(np.mean((scr.status[outside_margin]==1)==(np.hypot(x,y)[outside_margin]<B_CRIT)))
    summary=dict(critical_impact=B_CRIT, classification_correct_out_of_22=classification, convergence_slopes=rates,
                 strong_deflection_slope=float(linregress(-np.log(epsilons[2:9]),ref[2:9]).slope),
                 schwarzschild_screen_capture_agreement_outside_margin=accuracy, screen_margin=.03,
                 screen_unresolved=int(np.sum(scr.status==0)), screen_radial_residual=scr.radial_error)
    (output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
