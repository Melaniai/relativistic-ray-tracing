import unittest
import numpy as np
from matplotlib.path import Path
from relray.schwarzschild import B_CRIT, force, integrate, reference_deflection, strong_deflection
from relray.physical import physical_scales
from relray.kerr import horizon, isco, potentials, screen_constants, shadow_curve, trace_screen, trajectory


class SchwarzschildTests(unittest.TestCase):
    def test_photon_sphere_equilibrium(self):
        self.assertAlmostEqual(force(1/3),0.,places=15)

    def test_capture_and_escape(self):
        self.assertEqual(integrate(5.).status,'capture')
        self.assertEqual(integrate(5.4).status,'escape')

    def test_critical_boundary_both_sides(self):
        for side, expected in [(-1,'capture'),(1,'escape')]:
            self.assertEqual(integrate(B_CRIT*(1+side*1e-8),rtol=1e-12,atol=1e-14).status,expected)

    def test_deflection_reference(self):
        for b in (5.3,6.,20.,100.):
            ray=integrate(b,rtol=1e-12,atol=1e-14)
            self.assertLess(abs(ray.deflection-float(reference_deflection(b))),2e-8)

    def test_weak_field_limit(self):
        b=1000.
        self.assertLess(abs(float(reference_deflection(b))*b/4-1),.01)

    def test_strong_field_limit(self):
        b=B_CRIT*(1+1e-7)
        self.assertLess(abs(float(reference_deflection(b))-strong_deflection(b)),1e-4)

    def test_fixed_step_convergence(self):
        ref=float(reference_deflection(6.))
        for method, ratio in [('Euler',1.8),('Verlet',3.5),('RK4',10.)]:
            e1=abs(integrate(6.,method,h=.04).deflection-ref)
            e2=abs(integrate(6.,method,h=.02).deflection-ref)
            self.assertGreater(e1/e2,ratio)

    def test_invariant(self):
        self.assertLess(integrate(5.3,rtol=1e-12,atol=1e-14).invariant_error,1e-10)


class KerrTests(unittest.TestCase):
    def test_horizon_isco(self):
        self.assertEqual(horizon(0),2)
        self.assertAlmostEqual(isco(0),6)
        self.assertAlmostEqual(isco(.9),2.32088304176,places=9)
        self.assertGreater(isco(-.9),6)
        with self.assertRaises(ValueError):
            horizon(1)

    def test_physical_scales(self):
        q=physical_scales(1,0.,4.)
        self.assertAlmostEqual(q["outer_horizon_km"],2.95334,places=4)
        self.assertAlmostEqual(q["schwarzschild_static_clock_rate"],np.sqrt(.5))

    def test_initial_null_constraints(self):
        a=.9; inc=np.deg2rad(70); x=np.array([-5.,.3,3.]); y=np.array([2.,0.,-4.])
        xi,eta=screen_constants(x,y,inc,a)
        r,m=potentials(0,np.cos(inc),xi,eta,a)
        np.testing.assert_allclose(r,1,atol=1e-12)
        np.testing.assert_allclose(m,(y*np.sin(inc))**2,atol=1e-12)

    def test_schwarzschild_screen(self):
        g=np.linspace(-6,6,41); x,y=np.meshgrid(g,g)
        rays=trace_screen(x,y,disk=False)
        valid=np.abs(np.hypot(x,y)-B_CRIT)>.03
        np.testing.assert_array_equal(rays.status[valid]==1,np.hypot(x,y)[valid]<B_CRIT)
        self.assertFalse(np.any(rays.status==0))

    def test_kerr_screen_against_spherical_orbits(self):
        g=np.linspace(-6.5,6.5,51); x,y=np.meshgrid(g,g)
        for a in (.9,-.9,.99):
            rays=trace_screen(x,y,disk=False,a=a,step=.015)
            sx,sy=shadow_curve(a,np.deg2rad(70))
            expected=Path(np.c_[sx,sy]).contains_points(np.c_[x.ravel(),y.ravel()]).reshape(x.shape)
            self.assertGreater(np.mean(expected==(rays.status==1)),.997)
            self.assertTrue(np.all(np.isin(rays.status,[1,2])))

    def test_spin_mirror_symmetry(self):
        x=np.array([-6.,-4.,-2.,1.,3.,5.,7.]); y=np.array([0.,1.,2.,-3.,2.,-1.,1.])
        one=trace_screen(x,y,disk=False,a=.9)
        two=trace_screen(-x,y,disk=False,a=-.9)
        np.testing.assert_array_equal(one.status,two.status)

    def test_disk_hits_and_refinement(self):
        g=np.linspace(-15,15,51); x,y=np.meshgrid(g,g)
        a=.9
        coarse=trace_screen(x,y,a=a,step=.024)
        fine=trace_screen(x,y,a=a,step=.012)
        both=(coarse.status==3)&(fine.status==3)
        self.assertGreater(np.count_nonzero(both),100)
        self.assertTrue(np.all(fine.radius[both]>=isco(a)))
        self.assertTrue(np.all(fine.radius[both]<=25))
        self.assertGreater(np.mean(coarse.status==fine.status),.995)
        self.assertLess(np.quantile(np.abs(coarse.radius[both]-fine.radius[both]),.95),1e-4)
        self.assertLess(fine.radial_error,1e-5)

    def test_trajectory_equatorial(self):
        sol=trajectory(2.5,0.,a=.9,inclination=np.pi/2)
        self.assertTrue(sol.success)
        self.assertTrue(sol.t_events[0].size)
        self.assertLess(np.max(np.abs(sol.y[2])),1e-12)


if __name__=='__main__':
    unittest.main()
