"""Normal-mode benchmarks from docs/particle-verification.md and
docs/wilson-time-step-contact.md. All inputs to the tracker are in SI units.

The DOP853 reference values come from the verification scripts' single.csv
and rotation.csv. The error limits bound the original time discretization.
Keep the known missed contact test specific to the legacy chord method.
"""
import math
import unittest
from types import SimpleNamespace

import numpy as np
import vtk

from droplet_tracker.finite_wall import inset_patches
from track_particles import Boundaries, droplet_relaxation, relaxation_step, run, triangles


LIQUID, GAS, MU = 998.2, 1.204, 1.81e-5
# DOP853 reference values in m (free fall) and µm (rigid rotation).
FALL_500 = 1.20872088941
ROTATION = ((.11, 881.337507), (.26, 2018.445015))


class PrescribedFlow:
    """Evaluate a steady velocity field without introducing mesh interpolation error."""
    times = [0.]

    def __init__(self, velocity):
        self.velocity = velocity

    def sample(self, t, xyz):
        return self.velocity(xyz), np.ones(len(xyz), dtype=bool)

    sample_release = sample


class Unbounded:
    names = []
    patch_ids = np.empty(0, dtype=int)
    rebound_patches = []

    def stop_at_contact(self, start, end, velocity, target, tau, width, *, curved):
        return np.full(len(start), -1), np.full(len(start), np.inf)


class Record:
    def __init__(self, end):
        self.end = end
        self.events = []
        self.active = {}

    def inject(self, ids, times):
        pass

    def due(self, t):
        return t >= self.end

    def snapshot(self, t, ids, xyz):
        self.active = dict(zip(ids, xyz))

    def terminal(self, times, xyz, ids, status, patch):
        self.events.extend((i, status, patch, t, x) for i, t, x in zip(ids, times, xyz))


def track(flow, seeds, end, dt, boundary=None, **settings):
    args = SimpleNamespace(patch=None, outlet=[], wall=[], start=0., end=end, dt=dt,
                           injection_duration=0., output=None, flow_csv=None,
                           diameter=None, tau=0., liquid_density=LIQUID, gas_density=GAS,
                           gas_viscosity=MU, drag_model="sphereDrag", gravity=[0., 0., 0.],
                           initial_velocity=[0., 0., 0.])
    vars(args).update(settings)
    record = Record(end)
    record.fallbacks = run(args, flow=PrescribedFlow(flow), patches={}, boundaries=boundary or Unbounded(),
                           seeds=np.asarray(seeds, dtype=float), observer=record)
    return record


def wind_distance(diameter, wind):
    """Integrate the analytical slip over one tau0, splitting at Re_p = 1000."""
    tau0 = LIQUID*diameter**2/(18*MU)
    k = GAS*diameter/MU
    slip = min(wind, 1000/k)
    # Dimensionless time s = t/tau0. Above the threshold, 1/w is linear in s.
    rate = .424*k/24
    change = (1/slip - 1/wind)/rate
    integral = math.log(wind/slip)/rate
    nodes, weights = np.polynomial.legendre.leggauss(32)
    s = (nodes+1)*(1-change)/2
    w = slip*np.exp(-s)/(1 + (k*slip)**(2/3)*(1-np.exp(-2*s/3))/6)**1.5
    integral += (1-change)/2 * (weights @ w)
    return tau0*(wind-integral)


def uniform_distance(diameter, wind, gravity, steps, **settings):
    tau0 = LIQUID*diameter**2/(18*MU)
    result = track(lambda xyz: np.broadcast_to([wind, 0., 0.], xyz.shape),
                   [[0., 0., 0.]], tau0, tau0/steps,
                   diameter=diameter, gravity=[gravity, 0., 0.], **settings)
    return result.active[0][0]


def radial_drift(st, step_us, integrator):
    radius = .0381
    speed = 1.56e-5*10000/.0103
    diameter = .0103*math.sqrt(9*st/(770*10000))

    def rotation(xyz):
        return np.column_stack((-xyz[:, 1], xyz[:, 0], np.zeros(len(xyz))))*(speed/radius)

    result = track(rotation, [[radius, 0., 0.]], .004, step_us*1e-6,
                   initial_velocity=[0., speed, 0.], diameter=diameter,
                   liquid_density=908.6, gas_density=1.18, gas_viscosity=1.8408e-5,
                   integrator=integrator)
    return (np.linalg.norm(result.active[0])-radius)*1e6


class IntegrationTests(unittest.TestCase):
    def test_constant_relaxation_uniform_wind(self):
        tau = np.array([[.01]])
        gas = np.array([[0., 1., 0.]])
        for steps in (1, 10, 100):
            x = v = np.zeros_like(gas)
            dt = tau.item()/steps
            for j in range(1, 5*steps+1):
                x, v = relaxation_step(x, v, gas, tau, 0., dt)
                if j in (steps, 5*steps):
                    t = j*dt
                    exact_v = gas*(1-math.exp(-t/tau.item()))
                    np.testing.assert_allclose(v, exact_v, rtol=1e-12, atol=1e-14)
                    np.testing.assert_allclose(x, t*gas-tau*exact_v, rtol=1e-12, atol=1e-14)

    def check_distance(self, diameter, wind, gravity, reference, max_error):
        previous = math.inf
        previous_mid = math.inf
        for steps in (20, 40, 80, 160, 320):
            with self.subTest(steps=steps):
                args = diameter, wind, gravity, steps
                error = abs(uniform_distance(*args)/reference-1)
                # Bound the current first-order error without requiring its sign.
                self.assertLess(error, max_error*20/steps)
                self.assertLessEqual(error, .55*previous + 1e-12)
                previous = error
                mid = abs(uniform_distance(*args, integrator="midpoint")/reference-1)
                self.assertLess(mid, .5*error)
                # Smooth acceleration, excluding the Re_p = 1000 transition.
                if wind == 10.:
                    self.assertLess(mid, previous_mid/2**1.8)
                previous_mid = mid

    def test_free_fall_transient_distance(self):
        # DOP853 reference distance [m] at tau0, positive x downwards, buoyancy on.
        for um, distance, limit in ((10, 3.38234117059e-7, 1.3e-5),
                                    (100, .00326072510007, .0012),
                                    (200, .0472785630219, .0036),
                                    (500, FALL_500, .008)):
            with self.subTest(diameter_um=um):
                self.check_distance(um*1e-6, 0., 9.81, distance, limit)

    def test_settling_speed_balances_weight_minus_buoyancy(self):
        acceleration = 9.81*(1-GAS/LIQUID)
        gravity = np.array([acceleration, 0., 0.])
        for um in (10, 100, 200, 500):
            with self.subTest(diameter_um=um):
                d = um*1e-6
                tau0 = LIQUID*d**2/(18*MU)
                x = v = np.zeros((1, 3))
                for _ in range(400):  # 20 tau0, 20 steps per tau0
                    tau = droplet_relaxation(-v, d, LIQUID, GAS, MU)
                    x, v = relaxation_step(x, v, 0., tau, gravity, tau0/20)
                speed = v[0, 0]
                re = GAS*d*speed/MU
                self.assertTrue(0 < re < 1000)
                cd = 24/re*(1+re**(2/3)/6)
                drag = .5*GAS*cd*speed**2*(math.pi*d**2/4)
                weight = LIQUID*(math.pi*d**3/6)*acceleration
                self.assertAlmostEqual(drag/weight, 1., delta=3e-9)
                # The tracker records positions. Compare the mean speed in
                # the final step to the force-balanced speed above.
                def fall(steps):
                    result = track(np.zeros_like, [[0., 0., 0.]], steps*tau0/20, tau0/20,
                                   diameter=d, gravity=[9.81, 0., 0.], integrator="midpoint")
                    return result.active[0][0]

                self.assertAlmostEqual((fall(400)-fall(399))/(tau0/20)/speed, 1., delta=3e-9)

    def test_acceleration_from_rest_in_uniform_wind(self):
        for um, wind, limit in ((10, 10., .0045), (100, 10., .011), (200, 10., .013),
                                (500, 10., .015), (500, 40., .021)):
            with self.subTest(diameter_um=um, wind=wind):
                d = um*1e-6
                self.check_distance(d, wind, 0., wind_distance(d, wind), limit)

    def test_radial_drift_in_rigid_rotation(self):
        # DOP853 reference radial displacement [um] after 4 ms, no gravity.
        for st, reference in ROTATION:
            previous = math.inf
            previous_mid = math.inf
            for step_us in (40, 20, 10, 5, 2.5):
                with self.subTest(st=st, step_us=step_us):
                    error = abs(radial_drift(st, step_us, "start")-reference)
                    self.assertLess(error, 12.1*step_us)
                    self.assertLessEqual(error, .51*previous + 1e-6)
                    previous = error
                    mid = abs(radial_drift(st, step_us, "midpoint")-reference)
                    self.assertLess(mid, .01*error)
                    if step_us <= 10:
                        self.assertLess(mid, previous_mid/2**1.8)
                    previous_mid = mid

    def test_midpoint_preserves_constant_tau_solution_for_long_steps(self):
        for ratio in (.01, 1., 100.):
            with self.subTest(ratio=ratio):
                dt = ratio*.001
                result = track(lambda xyz: np.broadcast_to([2., 0., 0.], xyz.shape),
                               [[0., 0., 0.]], dt, dt, tau=.001, gravity=[0., 0., -9.81],
                               integrator="midpoint")
                expected = np.array([2., 0., -.00981])*(dt+.001*math.expm1(-ratio))
                np.testing.assert_allclose(result.active[0], expected, rtol=1e-12, atol=1e-16)
                self.assertEqual(result.fallbacks, 0)

    def test_midpoint_requires_normal_inertial_tracking(self):
        for settings in ({}, dict(tau=.01, parcel_tracking=True)):
            with self.assertRaisesRegex(ValueError, "midpoint"):
                track(np.zeros_like, [[0., 0., 0.]], .1, .01, integrator="midpoint", **settings)


def ceiling(radius, half_width=.001, **options):
    """A single horizontal wall at z=0 with the fluid on its negative side."""
    plane = vtk.vtkPlaneSource()
    plane.SetOrigin(-half_width, -half_width, 0.)
    plane.SetPoint1(half_width, -half_width, 0.)
    plane.SetPoint2(-half_width, half_width, 0.)
    plane.SetOutputPointsPrecision(vtk.vtkAlgorithm.DOUBLE_PRECISION)
    plane.Update()
    patches = {"wall": triangles(plane.GetOutput())}
    contact = inset_patches(patches, {"wall"}, radius, faceted=True)
    return Boundaries(contact, {"wall"}, set(), **options)


class ContactTests(unittest.TestCase):
    tau = .001
    g = 9.81

    def rise(self, t):
        s = t/self.tau
        return self.g*self.tau**2 * (-2*math.expm1(-s)-s)

    def launch(self, wall, radius, gaps, dt, **settings):
        seeds = [[.00025, -.0001, -radius-gap] for gap in gaps]
        return track(np.zeros_like, seeds, .002, dt, boundary=wall, tau=self.tau,
                     gravity=[0., 0., -self.g], initial_velocity=[0., 0., self.g*self.tau], **settings)

    def test_midpoint_does_not_sample_through_wall_or_end_neighbour_early(self):
        def gas(xyz):
            self.assertTrue((xyz[:, 2] < 0).all())
            return np.column_stack((100*xyz[:, 2], np.zeros(len(xyz)), np.ones(len(xyz))))

        for action in ("stick", "rebound"):
            wall = ceiling(0., .1, wall_interaction=action)
            settings = dict(boundary=wall, tau=.01, initial_velocity=[0., 0., 1.])
            seeds = [[.001, 0., -.00025], [.001, 0., -.002]]
            start = track(gas, seeds, .001, .001, **settings)
            mid = track(gas, seeds, .001, .001, integrator="midpoint", **settings)
            self.assertEqual(mid.fallbacks, 1)
            self.assertEqual(set(mid.active), set(start.active))
            if action == "stick":
                self.assertEqual(len(mid.events), 1)
                self.assertEqual(mid.events[0][:3], (0, "deposited", "wall"))
                self.assertAlmostEqual(mid.events[0][3], .00025)
            else:
                self.assertFalse(mid.events)
                np.testing.assert_allclose(mid.active[0], start.active[0])
            # The other particle sees Ux = -0.15 at z = -0.0015 m.
            expected = .001 - .15*(.001+.01*math.expm1(-.1))
            self.assertAlmostEqual(mid.active[1][0], expected, delta=1e-15)

    def test_legacy_chord_misses_ceiling_between_endpoints(self):
        # Characterize the old algorithm only. The true first contact is on the
        # rising branch, even though the chord from 500 to 1000 us misses it.
        gap = 2.943e-6
        self.assertLess(self.rise(.0005), gap)
        self.assertLess(self.rise(.001), gap)
        self.assertGreater(self.rise(self.tau*math.log(2)), gap)
        for radius in (0., 6e-6):
            with self.subTest(radius=radius):
                wall = ceiling(radius, wall_interaction="stick")
                result = self.launch(wall, radius, [gap], .0005, contact_path="chord")
                self.assertFalse(result.events)
                self.assertEqual(set(result.active), {0})
                self.assertAlmostEqual(result.active[0][2], self.rise(.002)-gap-radius, delta=1e-15)

    def test_ceiling_first_contact_and_clearance(self):
        peak = self.tau*math.log(2)
        clear = 3.1392e-6
        self.assertGreater(clear, self.rise(peak))
        for radius in (0., 6e-6):
            wall = ceiling(radius, wall_interaction="stick")
            for gap in (1.962e-6, 2.943e-6):
                # Invert the analytical displacement only up to the apex.
                left, right = 0., peak
                for _ in range(50):
                    mid = (left+right)/2
                    if self.rise(mid) < gap:
                        left = mid
                    else:
                        right = mid
                exact = (left+right)/2
                for step_us in (500, 250, 125, 62.5, 31.25, 15.625, 7.8125):
                    with self.subTest(radius=radius, gap=gap, step_us=step_us):
                        dt = step_us*1e-6
                        result = self.launch(wall, radius, [gap, clear], dt)
                        self.assertEqual(set(result.active), {1})
                        self.assertEqual(len(result.events), 1)
                        i, status, patch, time, pos = result.events[0]
                        self.assertEqual((i, status, patch), (0, "deposited", "wall"))
                        np.testing.assert_allclose(pos, [.00025, -.0001, -radius], atol=1e-15, rtol=0)
                        self.assertAlmostEqual(time, exact, delta=1e-13)
                        # Check the legacy mode against linear interpolation
                        # on the original step, including the missed contact.
                        legacy = self.launch(wall, radius, [gap, clear], dt, contact_path="chord")
                        t = math.floor(exact/dt)*dt
                        if self.rise(t+dt) < gap:
                            self.assertFalse(legacy.events)
                        else:
                            chord = t + dt*(gap-self.rise(t))/(self.rise(t+dt)-self.rise(t))
                            self.assertEqual(len(legacy.events), 1)
                            self.assertAlmostEqual(legacy.events[0][3], chord, delta=1e-13)

    def test_inclined_wall_with_individual_turns_and_near_misses(self):
        plane = vtk.vtkPlaneSource()
        plane.SetOutputPointsPrecision(vtk.vtkAlgorithm.DOUBLE_PRECISION)
        plane.SetNormal(.3, -.4, .5)
        plane.Update()
        n = np.array(plane.GetNormal())
        tangent = np.cross(n, [1., 0., 0.])
        wall = Boundaries({"wall": triangles(plane.GetOutput())}, {"wall"}, set(), "stick")
        rng = np.random.default_rng(31415)
        shape = (2048, 1)
        tau = 10**rng.uniform(-4, -2, shape)
        h = tau*rng.uniform(1.1, 3.8, shape)
        hit = tau*rng.uniform(.1, .6, shape)
        v = n + rng.uniform(-1, 1, shape)*tangent
        target = -n + rng.uniform(-1, 1, shape)*tangent

        def displacement(t):
            return target*t - tau*(v-target)*np.expm1(-t/tau)

        # Place the origin on each trajectory before its normal turning
        # point, then move the apex 1 nm to the fluid side for a clear miss.
        start = -displacement(hit)
        end = start + displacement(h)
        faces, fraction = wall.stop_at_contact(start, end, v, target, tau, h, curved=True)
        self.assertTrue((faces >= 0).all())
        np.testing.assert_allclose(fraction[:, None]*h, hit, atol=1e-13, rtol=0)
        np.testing.assert_allclose(end, 0., atol=1e-13, rtol=0)
        start = -displacement(tau*math.log(2)) - n*1e-9
        end = start + displacement(h)
        faces, _ = wall.stop_at_contact(start, end, v, target, tau, h, curved=True)
        self.assertTrue((faces < 0).all())

    def test_predictor_cannot_skip_a_wall_crossed_before_half_step(self):
        wall = ceiling(0., wall_interaction="stick")
        result = self.launch(wall, 0., [2.943e-6, 3.1392e-6], .002, integrator="midpoint")
        self.assertEqual(result.fallbacks, 1)
        self.assertEqual(set(result.active), {1})
        self.assertEqual(len(result.events), 1)
        self.assertAlmostEqual(result.events[0][3], .000578316489072508, delta=1e-13)

    def test_curved_contact_is_on_finite_triangle_and_uses_actual_time(self):
        wall = ceiling(0., .0005, wall_interaction="stick")
        # Both trajectories cross the infinite plane. The second moves
        # past the rim before it reaches the ceiling.
        seeds = [[x, 0., -2.943e-6] for x in (-.0002, 0.)]
        result = track(lambda x: np.broadcast_to([1., 0., 0.], x.shape), seeds,
                       .001, .001, boundary=wall, tau=self.tau,
                       gravity=[0., 0., -self.g], initial_velocity=[1., 0., self.g*self.tau])
        self.assertEqual(set(result.active), {1})
        self.assertEqual(len(result.events), 1)
        i, status, patch, time, pos = result.events[0]
        self.assertEqual((i, status, patch), (0, "deposited", "wall"))
        self.assertAlmostEqual(time, .000578316489072508, delta=1e-13)
        np.testing.assert_allclose(pos, [time-.0002, 0., 0.], atol=1e-15, rtol=0)

    def test_return_from_wall_and_tangential_departure(self):
        wall = ceiling(0., wall_interaction="stick")
        # The particle first travels into the fluid and returns to z=0.
        # t/tau solves s = 2 (1 - exp(-s)) on the nonzero branch.
        result = track(np.zeros_like, [[0., 0., 0.]], .002, .002, boundary=wall,
                       tau=self.tau, gravity=[0., 0., self.g],
                       initial_velocity=[0., 0., -self.g*self.tau])
        self.assertEqual(len(result.events), 1)
        self.assertAlmostEqual(result.events[0][3]/self.tau, 1.59362426004, delta=1e-11)
        result = track(np.zeros_like, [[0., 0., 0.]], .002, .002, boundary=wall,
                       tau=self.tau, gravity=[0., 0., -self.g], initial_velocity=[.2, 0., 0.])
        self.assertFalse(result.events)
        self.assertLess(result.active[0][2], 0.)

    def test_decelerating_oblique_impact_and_remaining_flight(self):
        start = np.array([.001, -.003, -.001])
        tau, end = .01, .004
        for radius in (0., 50e-6):
            stick = ceiling(radius, .1, wall_interaction="stick")
            for degrees in (0, 30, 60, 80):
                angle = math.radians(degrees)
                v = 2*np.array([.8*math.sin(angle), .6*math.sin(angle), math.cos(angle)])
                settings = dict(tau=tau, initial_velocity=v)
                travel = (.001-radius)/v[2]
                exact_t = -tau*math.log1p(-travel/tau)
                contact = start + travel*v
                result = track(np.zeros_like, [start], end, end, boundary=stick, **settings)
                self.assertEqual(len(result.events), 1)
                self.assertAlmostEqual(result.events[0][3], exact_t, delta=1e-14)
                np.testing.assert_allclose(result.events[0][4], contact, rtol=0, atol=1e-14)
                for e, damping in ((1., 0.), (.8, .25), (.4, .8), (0., .5)):
                    with self.subTest(radius=radius, degrees=degrees, e=e, damping=damping):
                        wall = ceiling(radius, .1, restitution=e, tangential_damping=damping)
                        result = track(np.zeros_like, [start], end, end, boundary=wall, **settings)
                        outgoing = v*math.exp(-exact_t/tau)*np.array([1-damping, 1-damping, -e])
                        expected = contact - tau*math.expm1(-(end-exact_t)/tau)*outgoing
                        np.testing.assert_allclose(result.active[0], expected, rtol=0, atol=1e-14)

    def test_oblique_impacts_on_stationary_plane(self):
        start = np.array([.001, -.003, -.001])
        end = .004
        for radius in (0., 50e-6):
            for e, damping in ((1., 0.), (.8, .25), (.4, .8), (0., .5)):
                wall = ceiling(radius, .1, restitution=e, tangential_damping=damping)
                for degrees in (0, 30, 60, 80):
                    with self.subTest(radius=radius, e=e, damping=damping, degrees=degrees):
                        angle = math.radians(degrees)
                        v = 2*np.array([.8*math.sin(angle), .6*math.sin(angle), math.cos(angle)])
                        exact_t = (.001-radius)/v[2]
                        contact = start + exact_t*v
                        outgoing = v*np.array([1-damping, 1-damping, -e])
                        faces, fractions = wall.first_faces(start[None, :], (start+end*v)[None, :])
                        self.assertGreaterEqual(faces[0], 0)
                        hit = end*fractions[0]
                        self.assertAlmostEqual(hit, exact_t, delta=1e-14)
                        point = start+hit*v
                        np.testing.assert_allclose(point, contact, rtol=0, atol=1e-13)
                        pos, speed, live = wall.after_rebound(
                            faces[0], point, v, None, None, end-hit,
                            lambda *args: self.fail("Unexpected second impact"))
                        self.assertTrue(live)
                        self.assertLessEqual(np.linalg.norm(speed), 2+1e-13)
                        np.testing.assert_allclose(speed, outgoing, rtol=0, atol=1e-13)
                        np.testing.assert_allclose(pos, contact+(end-exact_t)*outgoing,
                                                   rtol=0, atol=1e-13)
