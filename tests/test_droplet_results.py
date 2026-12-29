import csv
import json
import math
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from droplet_app import Jobs, case_info
from droplet_tracker.droplet_results import calculate, injection_groups, prepare, read_result
from droplet_tracker.gas_properties import gas_properties
from droplet_tracker.parallel_sampling import capacity, sampling_plan
from test_parcel_tracking import two_boxes
from track_particles import CellPointFlow, Flow, sample_surface


def make_case(directory):
    """A steady unit cube with two cells and two outlets, U = (1, 0, 0) m/s."""
    mesh = directory/"constant/polyMesh"
    mesh.mkdir(parents=True)
    (directory/"0").mkdir()
    marker = directory/"box.foam"
    marker.touch()

    def write(path, kind, body):
        path.write_text("FoamFile\n{\n    version 2.0;\n    format ascii;\n"
                        f"    class {kind};\n    object {path.name};\n}}\n{body}\n",
                        encoding="ascii")

    def sequence(items):
        return f"{len(items)}\n(\n" + "\n".join(items) + "\n)"

    points = [f"({x} {y} {z})" for z in (0, 1) for y in (0, .5, 1) for x in (0, 1)]
    write(mesh/"points", "vectorField", sequence(points))
    write(mesh/"faces", "faceList", sequence([
        "4(2 8 9 3)", "4(0 6 8 2)", "4(2 8 10 4)", "4(1 3 9 7)", "4(3 5 11 9)",
        "4(0 1 7 6)", "4(4 10 11 5)", "4(0 2 3 1)", "4(2 4 5 3)", "4(6 7 9 8)", "4(8 9 11 10)",
    ]))
    write(mesh/"owner", "labelList", sequence("00101010101"))
    write(mesh/"neighbour", "labelList", sequence(["1"]))
    write(mesh/"boundary", "polyBoundaryMesh", sequence([
        "inlet { type patch; nFaces 2; startFace 1; }",
        "outletA { type patch; nFaces 1; startFace 3; }",
        "outletB { type patch; nFaces 1; startFace 4; }",
        "walls { type wall; nFaces 6; startFace 5; }",
    ]))
    write(directory/"0/U", "volVectorField", """dimensions [0 1 -1 0 0 0 0];
internalField uniform (1 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (1 0 0); }
    outletA { type zeroGradient; }
    outletB { type zeroGradient; }
    walls { type slip; }
}""")
    return marker


def config(marker):
    return dict(case=str(marker), engine="vtk", mode="count", wall="stick",
                inlet="inlet", outlets=["outletA", "outletB"], seed=42,
                start=0., end=1.25, duration=.5, interval=.25, dt=.05,
                velocity=None, gravity=[0., 0., 0.], rho=850., gas=1.2, mu=1.81e-5,
                amount=2., rows=[dict(diameter=20, count=32, percent=40),
                                 dict(diameter=100, count=16, percent=60)])


def points(result, frame, group=-1):
    return np.frombuffer(read_result(result, "points", frame, group), dtype="<f8").reshape(-1, 7)


def scalar(folder, name, a, b):
    dims = "1 -3 0" if name == "rho" else "0 2 -1"
    (folder/name).write_text(f"""FoamFile
{{
    version 2.0;
    format ascii;
    class volScalarField;
    object {name};
}}
dimensions [{dims} 0 0 0 0];
internalField nonuniform List<scalar> 2 ({a} {b});
boundaryField
{{
    inlet {{ type zeroGradient; }}
    outletA {{ type zeroGradient; }}
    outletB {{ type zeroGradient; }}
    walls {{ type zeroGradient; }}
}}
""", encoding="ascii")


class DropletResultsTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.config = config(make_case(self.folder/"case"))

    def test_sampling_settings_and_total_cache_limit(self):
        self.assertEqual(sampling_plan(20), (1, 1024))
        self.assertEqual(sampling_plan(8, 4), (1, 1024))
        with patch("droplet_tracker.parallel_sampling.os.cpu_count", return_value=32):
            self.assertEqual(sampling_plan(764), (1, 8192))
            self.assertEqual(sampling_plan(2048), (2, 8192))
            self.assertEqual(sampling_plan(10000), (4, 8192))
        self.assertEqual(sampling_plan(1000, 8, 3), (3, 3))
        self.assertEqual([capacity(11, 4, rank) for rank in range(4)], [3, 3, 3, 2])
        for key, invalid in (("workers", [-1, 17, 1.5, True, None]),
                             ("cell_cache_size", [-1, .5, True, "1024", None])):
            for value in invalid:
                with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                    prepare(dict(self.config, **{key: value}))
        settings = dict(self.config, inlet_interaction="escape", workers=4, cell_cache_size=2048)
        Jobs(self.folder).defaults({"settings": settings})
        saved = Jobs(self.folder).defaults({})
        self.assertEqual((saved["workers"], saved["cell_cache_size"]), (4, 2048))

    def test_integrator_defaults_and_parcel_validation(self):
        jobs = Jobs(self.folder)
        c = dict(self.config, integrator="midpoint", inlet_interaction="escape")
        jobs.defaults({"settings": c})
        self.assertEqual(Jobs(self.folder).defaults({})["integrator"], "midpoint")
        for change in (dict(integrator="other"), dict(engine="parcel")):
            with self.assertRaises(ValueError):
                jobs.defaults({"settings": dict(c, **change)})
        self.assertEqual(jobs.defaults({})["integrator"], "midpoint")

    def test_contact_path_defaults_validation_and_offline_results(self):
        jobs = Jobs(self.folder)
        config = dict(self.config, inlet_interaction="escape", velocity=[1., 0., -10.],
                      end=.1, duration=0., rows=[dict(diameter=2000, count=24)])
        jobs.defaults({"settings": dict(config, contact_path="chord")})
        self.assertEqual(jobs.defaults({})["contact_path"], "chord")
        for settings in (dict(contact_path="other"), dict(contact_path="curve", engine="parcel")):
            with self.assertRaisesRegex(ValueError, "交差判定"):
                prepare(dict(config, **settings))
        paths = [self.folder/(name+".drops") for name in ("default", "curve", "chord")]
        calculate(config, paths[0])
        calculate(dict(config, contact_path="curve"), paths[1])
        calculate(dict(config, contact_path="chord"), paths[2])
        (self.folder/"case").rename(self.folder/"offline")
        for path, name in zip(paths, ("curve", "curve", "chord")):
            self.assertEqual(json.loads(read_result(path, "summary"))["contact_path"], name)
        np.testing.assert_array_equal(points(paths[0], 0), points(paths[1], 0))
        # Sort by particle ID before comparing terminal times.
        def times(path):
            rows = points(path, 0)
            return rows[rows[:, 5].argsort(), 6]
        self.assertTrue(np.any(times(paths[1]) < times(paths[2])))

    def test_midpoint_at_individual_times_uses_local_gas_and_buoyancy(self):
        case = self.folder/"case"
        (case/"1").mkdir()
        (case/"1/U").write_text((case/"0/U").read_text().replace("(1 0 0)", "(3 0 0)"))
        for t in (0, 1):
            scalar(case/str(t), "rho", 1+t, 1+t)
            scalar(case/str(t), "nu", (1+t)*1e-5, (1+t)*1e-5)
        c = dict(self.config, integrator="midpoint", duration=.125, dt=.125, end=.125,
                 velocity=[0., 0., 0.], gravity=[1., 0., 0.], rows=[dict(diameter=100, count=4)])
        path = self.folder/"midpoint.drops"
        calculate(c, path)
        (self.folder/"case").rename(self.folder/"offline")
        saved = json.loads(read_result(path, "summary"))
        self.assertEqual(saved["integrator"], "midpoint")
        self.assertEqual(saved["groups"][0]["midpoint_fallbacks"], 0)
        xyz = points(path, 0)
        birth = xyz[:, 3]
        np.testing.assert_allclose(birth, np.arange(4)*.03125)
        h = c["end"]-birth

        def coefficients(t, speed):
            rho, nu, gas = 1+t, (1+t)*1e-5, 1+2*t
            re = np.abs(gas-speed)*1e-4/nu
            tau = c["rho"]*1e-8/(18*rho*nu*(1+re**(2/3)/6))
            return tau, gas+tau*(1-rho/c["rho"])

        tau, terminal = coefficients(birth, 0.)
        v_half = terminal*(1-np.exp(-.5*h/tau))
        tau, terminal = coefficients(birth+.5*h, v_half)
        expected = terminal*(h+tau*np.expm1(-h/tau))
        np.testing.assert_allclose(xyz[:, 0], expected, rtol=2e-7)

    def test_invalid_midpoint_only_falls_back_for_affected_particle(self):
        c = dict(self.config, velocity=[0., 0., 0.], duration=0., dt=.01, end=.01,
                 rows=[dict(diameter=100, count=3)])
        sample = Flow.sample

        def invalidate(flow, t, xyz):
            values, ok = sample(flow, t, xyz)
            if t == .005:
                ok[1] = False
                values[1] = np.nan
            return values, ok

        paths = [self.folder/(name+".drops") for name in ("default", "start", "midpoint", "mixed")]
        calculate(c, paths[0])
        calculate(dict(c, integrator="start"), paths[1])
        np.testing.assert_array_equal(points(paths[0], 0), points(paths[1], 0))
        c["integrator"] = "midpoint"
        calculate(c, paths[2])
        with patch.object(Flow, "sample", invalidate):
            s = calculate(c, paths[3])
        self.assertEqual(s["groups"][0]["midpoint_fallbacks"], 1)
        expected = points(paths[2], 0).copy()
        self.assertNotEqual(expected[1, 0], points(paths[0], 0)[1, 0])
        expected[1] = points(paths[0], 0)[1]
        np.testing.assert_array_equal(points(paths[3], 0), expected)

    def test_midpoint_mass_and_count_by_size_with_sticking_and_exits(self):
        c = dict(self.config, mode="mass", integrator="midpoint", velocity=[1., 0., -3.],
                 rows=[dict(diameter=2000, count=32, percent=40),
                       dict(diameter=20, count=16, percent=60)])
        s = calculate(c, self.folder/"mass.drops")
        for g, fraction in zip(s["groups"], (.4, .6)):
            counts = np.array(g["inventory"])
            np.testing.assert_array_equal(counts[:, 0], counts[:, 1:].sum(axis=1))
            self.assertFalse(counts[:, 4].any())
            self.assertEqual(counts[-1, 0], g["count"])
            self.assertAlmostEqual(counts[-1, 1:].sum()*g["mass_kg"], .002*fraction)
        self.assertGreater(s["groups"][0]["inventory"][-1][2], 0)
        self.assertGreater(s["groups"][0]["midpoint_fallbacks"], 0)
        self.assertGreater(sum(s["groups"][1]["inventory"][-1][5:7]), 0)

    def test_parallel_matches_serial_including_deposits_and_transient_fields(self):
        self.check_parallel_tracking("start")

    def test_parallel_midpoint_matches_serial(self):
        self.check_parallel_tracking("midpoint")

    def check_parallel_tracking(self, integrator):
        case = self.folder/"case"
        (case/"2").mkdir()
        (case/"2/U").write_text((case/"0/U").read_text().replace("(1 0 0)", "(2 0 0)"))
        for t in (0, 2):
            scalar(case/str(t), "rho", 1+t, 2+t)
        c = dict(self.config, integrator=integrator, interval=.1, duration=.2, velocity=[1., 0., -3.],
                 rows=[dict(diameter=2000, count=83), dict(diameter=20, count=55)])
        serial = self.folder/"serial.drops"
        parallel = self.folder/"parallel.drops"
        reference = calculate(dict(c, workers=1, cell_cache_size=1024), serial)
        result = calculate(dict(c, workers=2, cell_cache_size=3), parallel)
        self.assertEqual((result["workers_used"], result["cache_used"]), (2, 3))
        self.assertGreater(result["groups"][0]["inventory"][-1][2], 0)
        self.assertGreater(sum(result["groups"][1]["inventory"][-1][5:7]), 0)
        self.assertEqual(result["groups"], reference["groups"])
        self.assertEqual(result["times"], reference["times"])
        for key in ("particles", "trails"):
            self.assertEqual(read_result(parallel, key), read_result(serial, key))
        for frame in range(len(result["times"])):
            self.assertEqual(read_result(parallel, "points", frame), read_result(serial, "points", frame))

    def test_parallel_mixed_validity_and_worker_cleanup(self):
        marker = Path(self.config["case"])
        xyz = np.array([[.4, .8, .2], [.5, .5, .5], [.4, .2, .4], [1.1, .1, .1]]*9)
        expected = Flow(marker).sample(0., xyz)
        flow = Flow(marker, cell_cache_size=2, workers=2)
        try:
            for points_in, order in ((xyz, slice(None)), (xyz[::-1], slice(None, None, -1))):
                values, valid = flow.sample(0., points_in)
                np.testing.assert_array_equal(values, expected[0][order])
                np.testing.assert_array_equal(valid, expected[1][order])
            child, = flow.sampler.children
            self.assertIsNone(child.poll())
        finally:
            flow.close()
        self.assertIsNotNone(child.poll())

    def test_theme_survives_restart_and_reset_of_injection_defaults(self):
        folder = self.folder/"results"
        jobs = Jobs(folder)
        self.assertEqual(jobs.theme({}), "dark")
        for theme in ("dark", "light", "auto"):
            jobs.theme({"theme": theme})
            jobs.defaults({"settings": dict(self.config, inlet_interaction="escape")})
            jobs.defaults({"settings": None})
            self.assertEqual(Jobs(folder).theme({}), theme)

    def test_invalid_theme_falls_back_to_dark_and_invalid_write_is_rejected(self):
        jobs = Jobs(self.folder)
        for body in ('"unknown"', '{'):
            (self.folder/"theme.json").write_text(body, encoding="utf-8")
            self.assertEqual(jobs.theme({}), "dark")
        jobs.theme({"theme": "light"})
        with self.assertRaises(ValueError):
            jobs.theme({"theme": "unknown"})
        self.assertEqual(jobs.theme({}), "light")

    def test_defaults_survive_restart_without_case_or_flow(self):
        folder = self.folder/"results"
        jobs = Jobs(folder)
        self.assertIsNone(jobs.defaults({}))
        c = dict(self.config, inlet_interaction="rebound", restitution=.97, tangential_damping=.09,
                 velocity=[-10., 0., 0.], gas_properties={"nu": {"value": 1.5e-5}})
        for mode in ("count", "mass", "rate"):
            c["mode"] = mode
            jobs.defaults({"settings": c})
            saved = Jobs(folder).defaults({})
            expected = {k: v for k, v in c.items() if k not in ("case", "inlet", "outlets", "gas_properties")}
            self.assertEqual(saved, expected)
            self.assertEqual(prepare(dict(saved, inlet="feed", outlets=["exit"])), prepare(c))
        result = folder/"existing.drops"
        result.touch()
        jobs.defaults({"settings": None})
        self.assertIsNone(Jobs(folder).defaults({}))
        self.assertTrue(result.exists())

    def test_automatic_seed_is_saved_once_per_run_and_replays_all_frames(self):
        jobs = Jobs(self.folder)
        c = dict(self.config, seed=None, inlet_interaction="escape")
        first, second, replay = [self.folder/name for name in ("first.drops", "second.drops", "replay.drops")]
        with patch("droplet_tracker.droplet_results.secrets.randbits", side_effect=[0, 2**32-1]) as draw:
            jobs.defaults({"settings": c})
            self.assertIsNone(Jobs(self.folder).defaults({})["seed"])
            calculate(c, first)
            calculate(c, second)
            saved = json.loads(read_result(first, "summary"))
            self.assertEqual(saved["seed"], 0)
            self.assertEqual(json.loads(read_result(second, "summary"))["seed"], 2**32-1)
            self.assertIsNone(c["seed"])
            calculate(dict(c, seed=saved["seed"]), replay)
            self.assertEqual(draw.call_count, 2)
        self.assertNotEqual(read_result(first, "points", 0), read_result(second, "points", 0))
        for i in range(len(saved["times"])):
            self.assertEqual(read_result(first, "points", i), read_result(replay, "points", i))
        self.assertEqual(read_result(first, "particles"), read_result(replay, "particles"))

    def test_defaults_allow_blank_density_but_validate_before_replacing(self):
        jobs = Jobs(self.folder)
        c = dict(self.config, inlet_interaction="escape", rho=None, gas=None, mu=None)
        saved = jobs.defaults({"settings": c})
        self.assertIsNone(saved["rho"])
        with self.assertRaisesRegex(ValueError, "液体密度"):
            prepare(c)
        for changes in (dict(rows=c["rows"]*2), dict(mode="mass", rows=c["rows"][:1]),
                        dict(dt=0), dict(wall="rebound", restitution=-.1), dict(gas=-1)):
            with self.assertRaises(ValueError):
                jobs.defaults({"settings": dict(c, **changes)})
            self.assertEqual(jobs.defaults({}), saved)
        (self.folder/"defaults.json").write_text("{")
        with self.assertRaisesRegex(ValueError, "デフォルト"):
            jobs.defaults({})
        self.assertEqual(jobs.defaults({"settings": c}), saved)

    def test_case_viscosity_and_manual_or_constant_density(self):
        path = self.folder/"case/constant/transportProperties"
        path.write_text("// rho 8;\nnu nu [0 2 -1 0 0 0 0] 1.568e-5;\nsolid { rho 800; }")
        props = case_info(self.config["case"])["gas_properties"]
        self.assertEqual(set(props), {"nu"})
        c = dict(self.config, gas=1.204, mu=None)
        s = calculate(c, self.folder/"manual.drops")
        self.assertAlmostEqual(s["mu"], 1.887872e-5, places=14)
        self.assertEqual(s["gas"], 1.204)
        with self.assertRaises(ValueError):
            calculate(dict(c, gas=None), self.folder/"missing.drops")
        path.write_text(path.read_text()+"\nrho [1 -3 0 0 0 0 0] 1.5;")
        s = calculate(c, self.folder/"constant.drops")
        self.assertEqual(s["gas"], 1.5)
        self.assertAlmostEqual(s["mu"], 1.5*1.568e-5, places=14)
        self.assertEqual(s["rho"], self.config["rho"])

    def test_density_field_overrides_dictionary_and_changes_drag_and_buoyancy(self):
        case = self.folder/"case"
        (case/"constant/physicalProperties").write_text("nu 1.5e-5; rho 8;")
        scalar(case/"0", "rho", 1., 3.)
        c = dict(self.config, mu=None, gas=None, duration=0., end=.001, dt=.001,
                 gravity=[0., 0., -9.81], velocity=[0., 0., 0.],
                 rows=[dict(diameter=100, count=20)])
        inlet = Flow(case/"box.foam").boundary_surfaces()["inlet"]
        seeds = sample_surface(inlet, 20, np.random.default_rng(c["seed"]))
        result = self.folder/"field.drops"
        calculate(c, result)
        (self.folder/"case").rename(self.folder/"offline")
        s = json.loads(read_result(result, "summary"))
        self.assertTrue(s["gas_properties"]["rho"]["field"])
        self.assertIsNone(s["gas"])
        self.assertIsNone(s["mu"])
        xyz = points(result, 0)
        # The two cell values give nodal densities 1, 2 and 3 at y=0, .5, 1.
        density = 1 + 2*xyz[:, 1]
        self.assertGreater(np.ptp(density), 1.)
        reynolds = 1.e-4 / 1.5e-5
        tau = c["rho"]*1.e-8/(18*density*1.5e-5*(1+reynolds**(2/3)/6))
        travel = c["dt"] + tau*np.expm1(-c["dt"]/tau)
        np.testing.assert_allclose(xyz[:, 0], travel, rtol=1e-6, atol=1e-12)
        np.testing.assert_allclose(xyz[:, 2]-seeds[:, 2], -9.81*(1-density/c["rho"])*tau*travel,
                                   rtol=1e-6, atol=1e-12)

    def test_thermophysical_constants(self):
        case = self.folder/"case"
        (case/"constant/thermophysicalProperties").write_text(
            "mixture { equationOfState { rho 1.23; } transport { mu 1.9e-5; } }")
        s = calculate(dict(self.config, gas=None, mu=None), self.folder/"thermo.drops")
        self.assertEqual((s["gas"], s["mu"]), (1.23, 1.9e-5))

    def test_steady_density_uses_final_iteration(self):
        case = self.folder/"case"
        (case/"system").mkdir()
        (case/"system/fvSchemes").write_text("ddtSchemes { default steadyState; }")
        (case/"3000").mkdir()
        (case/"3000/U").write_bytes((case/"0/U").read_bytes())
        scalar(case/"3000", "rho", 1., 2.)
        props = gas_properties(case/"box.foam")
        self.assertEqual(props["rho"]["source"], "3000/rho")
        flow = Flow(case/"box.foam")
        flow.enable_gas_fields(props)
        value, ok = flow.sample(0., np.array([[.5, .25, .5]]))
        self.assertTrue(ok[0])
        self.assertAlmostEqual(value[0, 3], 1.25)

    def test_scalar_fields_interpolate_at_release_times(self):
        case = self.folder/"case"
        (case/"1").mkdir()
        (case/"1/U").write_bytes((case/"0/U").read_bytes())
        for t in (0, 1):
            scalar(case/str(t), "rho", 1+t, 1+t)
            scalar(case/str(t), "nu", (1+t)*1.e-5, (1+t)*1.e-5)
        flow = Flow(case/"box.foam")
        flow.enable_gas_fields(gas_properties(case/"box.foam"))
        times = np.array([0., .25, 1.])
        values, ok = flow.sample_release(times, np.array([[.5, .25, .5]]*3))
        self.assertTrue(ok.all())
        np.testing.assert_allclose(values[:, 3], 1+times)
        np.testing.assert_allclose(values[:, 4], (1+times)*1.e-5)
        (case/"1/rho").unlink()
        with self.assertRaisesRegex(ValueError, "1/rho"):
            gas_properties(case/"box.foam")

    def test_invalid_dimensions_and_density_are_rejected(self):
        case = self.folder/"case"
        path = case/"constant/transportProperties"
        path.write_text("nu [1 -1 -1 0 0 0 0] 1.5e-5;")
        with self.assertRaisesRegex(ValueError, "nu"):
            gas_properties(case/"box.foam")
        path.write_text("nu 1.5e-5;")
        scalar(case/"0", "rho", -1, 2)
        with self.assertRaisesRegex(ValueError, "rho"):
            calculate(self.config, self.folder/"invalid.drops")

    def test_simplefoam_iterations_are_not_seconds(self):
        case = self.folder/"case"
        (case/"system").mkdir()
        (case/"system/fvSchemes").write_text("ddtSchemes { default steadyState; }")
        initial = (case/"0/U").read_text()
        for iteration, speed in [(2750, 2), (3000, 4)]:
            folder = case/str(iteration)
            folder.mkdir()
            (folder/"U").write_text(initial.replace("(1 0 0)", f"({speed} 0 0)"))
        result = self.folder/"steady.drops"
        s = calculate(dict(self.config, duration=0., end=.125, dt=.025, interval=.125), result)
        self.assertTrue(s["steady"])
        self.assertEqual(s["flow_times"], [3000.])
        np.testing.assert_allclose(points(result, 0)[:, 0], .5, atol=1e-7)

    def test_transient_retains_multiple_times(self):
        case = self.folder/"case"
        (case/"system").mkdir()
        (case/"system/fvSchemes").write_text("// default steadyState;\nddtSchemes { default Euler; }")
        (case/"1").mkdir()
        (case/"1/U").write_text((case/"0/U").read_text().replace("(1 0 0)", "(3 0 0)"))
        flow = Flow(case/"box.foam")
        self.assertFalse(flow.steady)
        np.testing.assert_array_equal(flow.times, [0., 1.])
        u, valid = flow.sample(.25, np.array([[.5, .25, .5]]))
        self.assertTrue(valid[0])
        np.testing.assert_allclose(u, [[1.5, 0., 0.]])

    def test_two_outlets_and_positions_without_case(self):
        result = self.folder/"box.sqlite"
        calculate(self.config, result)
        (self.folder/"case").rename(self.folder/"offline")
        summary = json.loads(read_result(result, "summary"))
        np.testing.assert_allclose(summary["times"], [.25, .5, .75, 1., 1.25])
        surfaces = json.loads(read_result(result, "geometry"))
        self.assertEqual({p["name"] for p in surfaces}, {"inlet", "outletA", "outletB", "walls"})
        for i, group in enumerate(summary["groups"]):
            self.assertEqual(group["weight"], 1.)
            expected = 850 * 4/3 * math.pi * (group["diameter_um"] * 5e-7)**3
            self.assertTrue(math.isclose(group["mass_kg"], expected))
            n = group["count"]
            self.assertEqual(group["inventory"][0], [n//2, n//2, 0, 0, 0, 0, 0, 0])
            xyz = points(result, 2, i)
            self.assertEqual(len(xyz), n)
            self.assertTrue(np.isnan(xyz[:, 6]).all())
            np.testing.assert_allclose(xyz[:, 0], .75-xyz[:, 3], atol=1e-7)
            # No transverse motion. Every droplet leaves at its birth time + 1 s.
            exited = xyz[xyz[:, 3] <= .25]
            a = int((exited[:, 1] < .5).sum())
            self.assertTrue(0 < a < len(exited))
            self.assertEqual(group["inventory"][-1], [n, n-len(exited), 0, 0, 0, a, len(exited)-a, 0])
        self.assertEqual(len(points(result, 2)), 48)
        rows = list(csv.DictReader(read_result(result, "particles").decode("utf-8-sig").splitlines()))
        self.assertEqual(len(rows), 48)
        for g in summary["groups"]:
            selected = [r for r in rows if float(r["diameter_um"]) == g["diameter_um"]]
            for j, patch in enumerate(summary["outlets"]):
                self.assertEqual(sum(r["patch"] == patch for r in selected), g["inventory"][-1][5+j])
            for row in selected:
                if row["status"] == "escaped":
                    self.assertAlmostEqual(float(row["last_s"])-float(row["injection_s"]), 1.)
        for frame, group in ((-1, 0), (5, 0), (0, 2)):
            with self.assertRaises(ValueError):
                points(result, frame, group)

    def test_mass_and_rate_balances(self):
        # 2 g total and 2 g/s for 0.5 s have different mass but identical trajectories.
        histories = []
        for mode, kg in (("mass", .002), ("rate", .001)):
            result = self.folder/(mode+".sqlite")
            s = calculate(dict(self.config, mode=mode, interval=.21, end=1.27), result)
            np.testing.assert_allclose(s["times"], [.25, .5, .75, 1., 1.25, 1.27])
            inventory = np.array([g["inventory"] for g in s["groups"]])
            histories.append(inventory)
            np.testing.assert_array_equal(inventory[:, :, 0], inventory[:, :, 1:].sum(axis=2))
            for i, (g, fraction) in enumerate(zip(s["groups"], [.4, .6])):
                expected = kg*fraction
                self.assertAlmostEqual(g["mass_kg"] * g["count"], expected)
                radius = g["diameter_um"] * 5e-7
                actual = g["count"] * g["weight"] * 850 * (4/3) * math.pi * radius**3
                self.assertAlmostEqual(actual, expected)
                self.assertAlmostEqual(inventory[i, -1, 1:].sum() * g["mass_kg"], expected)
        np.testing.assert_array_equal(*histories)

    def test_track_all_mass_and_rate_use_one_particle_per_drop(self):
        # 0.001 g of water split equally between 100 µm and 200 µm.
        rows = [dict(diameter=100, percent=50), dict(diameter=200, percent=50, count=999)]
        for mode, amount in (("mass", .001), ("rate", .002)):
            c = dict(self.config, mode=mode, amount=amount, rho=1000., track_all=True, rows=rows)
            result = self.folder/(mode+".drops")
            preview = injection_groups(c)
            s = calculate(c, result)
            self.assertEqual([r["count"] for r in s["rows"]], [955, 119])
            self.assertTrue(s["track_all"])
            for g, p in zip(s["groups"], preview):
                self.assertEqual(g["count"], p["count"])
                self.assertEqual(g["weight"], 1)
                mass = 1000 * 4/3 * math.pi * (g["diameter_um"] * 5e-7)**3
                self.assertTrue(math.isclose(g["mass_kg"], mass))
                self.assertLessEqual(abs(g["count"] * mass - 5e-7), mass / 2)
                self.assertEqual(sum(g["inventory"][-1][1:]), g["count"])
            records = list(csv.DictReader(read_result(result, "particles").decode("utf-8-sig").splitlines()))
            self.assertEqual(len(records), 1074)
            self.assertTrue(all(float(r["drops_per_particle"]) == 1 for r in records))
            self.assertEqual(len(points(result, 1)), 1074)

    def test_full_drop_rounding_and_empty_sizes(self):
        one_g = 1000 * math.pi/6 * .001**3 * 1000
        c = dict(self.config, mode="mass", rho=1000., track_all=True,
                 rows=[dict(diameter=1000, percent=50), dict(diameter=10000, percent=50)])
        for fraction, count in ((.49, 0), (.5, 1), (1.49999, 1), (1.5, 2), (2.5, 3)):
            c["amount"] = 2 * fraction * one_g
            self.assertEqual([g["count"] for g in injection_groups(c)], [count, 0])
        result = self.folder/"zero.drops"
        s = calculate(c, result)
        self.assertFalse(np.any(s["groups"][1]["inventory"]))
        self.assertEqual(len(points(result, 1, 1)), 0)
        self.assertEqual(len(read_result(result, "particles").splitlines()), 4)
        with self.assertRaisesRegex(ValueError, "0個"):
            prepare(dict(c, amount=one_g*.1))
        with self.assertRaises(ValueError):
            prepare(dict(c, mode="count"))

    def test_full_drop_defaults_recompute_after_density_change(self):
        jobs = Jobs(self.folder)
        c = dict(self.config, inlet_interaction="escape", mode="mass", amount=.001,
                 track_all=True, rho=None, rows=[dict(diameter=100, percent=100)])
        jobs.defaults({"settings": c})
        saved = jobs.defaults({})
        self.assertTrue(saved["track_all"])
        self.assertIsNone(saved["rows"][0]["count"])
        saved["rho"] = 1000
        updated = jobs.defaults({"settings": saved})
        self.assertEqual(updated["rows"][0]["count"], 1910)
        self.assertEqual(injection_groups(dict(updated, rho=2000))[0]["count"], 955)
        large = injection_groups(dict(updated, amount=1., rows=[dict(diameter=20, percent=100)]))
        self.assertEqual(large[0]["count"], 238732415)

    def test_trails_match_saved_frames_and_stop_at_exit_offline(self):
        result = self.folder/"paths.drops"
        s = calculate(dict(self.config, end=2.), result)
        (self.folder/"case").rename(self.folder/"offline")
        self.assertEqual(len(points(result, len(s["times"])-1)), 0)
        frames = [points(result, i) for i in range(len(s["times"]))]
        for group in (-1, 0, 1):
            raw = np.frombuffer(read_result(result, "trails", group=group), dtype="<f8")
            self.assertEqual(raw[0], 1)
            vertices = raw[1:].reshape(-1, 6)
            for i, data in enumerate(frames):
                if group >= 0:
                    data = data[data[:, 4] == group]
                np.testing.assert_array_equal(vertices[vertices[:, 5] == i, :5], data[:, [0, 1, 2, 4, 5]])
        with self.assertRaises(ValueError):
            read_result(result, "trails", group=2)

    def test_trails_include_each_deposit_once_at_first_visible_frame(self):
        result = self.folder/"deposits.drops"
        s = calculate(dict(self.config, rows=[dict(diameter=2000, count=24)], duration=0.,
                           interval=.05, velocity=[1., 0., -10.]), result)
        vertices = np.frombuffer(read_result(result, "trails"), dtype="<f8")[1:].reshape(-1, 6)
        for p in points(result, len(s["times"])-1):
            path = vertices[vertices[:, 4] == p[5]]
            stop = np.searchsorted(s["times"], p[6])
            np.testing.assert_array_equal(path[:, 5], np.arange(stop+1))
            np.testing.assert_array_equal(path[-1, :3], p[:3])

    def test_exported_flow_recorders(self):
        # Existing two-box export has length 2 m and U = (4,0,0) m/s.
        data = two_boxes(self.folder)
        flow = CellPointFlow.__new__(CellPointFlow)
        flow.sampler, flow.times = data, np.array([0.])
        flow.boundary_surfaces = lambda: {name: data.patch_surface(name)
                                          for name in ("inlet", "outlet", "walls")}
        for engine, integrator in (("cell", "start"), ("cell", "midpoint"), ("parcel", "start")):
            result = self.folder/(engine+integrator+".drops")
            config = dict(self.config, engine=engine, integrator=integrator, outlets=["outlet"], mode="rate",
                          duration=.25, end=1., dt=.025, interval=.1)
            with patch("track_particles.CellPointFlow", return_value=flow):
                s = calculate(config, result)
            self.assertEqual(len(points(result, 2)), 48)
            self.assertEqual(len(points(result, 9)), 0)
            for g in s["groups"]:
                self.assertEqual(g["inventory"][-1], [g["count"], 0, 0, 0, 0, g["count"], 0])

    def test_stuck_points_only_after_contact(self):
        # The droplets hit the floor before reaching either outlet.
        result = self.folder/"stick.sqlite"
        c = dict(self.config, rows=[dict(diameter=2000, count=24)], duration=0.,
                 interval=.05, velocity=[1., 0., -10.])
        s = calculate(c, result)
        inventory = s["groups"][0]["inventory"]
        self.assertTrue(0 < inventory[0][2] < 24)
        self.assertEqual(inventory[-1], [24, 0, 24, 0, 0, 0, 0, 0])
        for frame, t in enumerate(s["times"]):
            records = points(result, frame)
            self.assertEqual(len(np.unique(records[:, 5])), 24)
            hit = records[np.isfinite(records[:, 6])]
            self.assertEqual(len(hit), inventory[frame][2])
            self.assertTrue((hit[:, 6] <= t).all())
            # The stored coordinate is the centre, one radius above the wall.
            np.testing.assert_allclose(hit[:, 2], .001, atol=1e-12)

    def test_vtk_default_uses_each_radius_and_preserves_original_geometry(self):
        c = dict(self.config, rows=[dict(diameter=d, count=60) for d in (2000, 100000)],
                 duration=0., interval=.05, velocity=[1., 0., -10.])
        new = self.folder/"finite.drops"
        old = self.folder/"point.drops"
        s = calculate(c, new)
        point = calculate(dict(c, contact_model="point"), old)
        self.assertEqual(s["contact_model"], "radius-slide")
        self.assertEqual(point["contact_model"], "point")
        self.assertEqual(s["bounds"], [0., 1., 0., 1., 0., 1.])
        self.assertEqual(read_result(new, "geometry"), read_result(old, "geometry"))
        for i, r in enumerate((.001, .05)):
            hit = points(new, len(s["times"])-1, i)
            self.assertEqual(len(hit), 60)
            self.assertTrue(np.isfinite(hit[:, 6]).all())
            np.testing.assert_allclose(hit[:, 2], r, atol=1e-12)
            self.assertTrue(((hit[:, 1] >= r) & (hit[:, 1] <= 1-r)).all())
            np.testing.assert_allclose(points(old, len(s["times"])-1, i)[:, 2], 0., atol=1e-12)

    def test_impossible_radius_reports_diameter(self):
        c = dict(self.config, rows=[dict(diameter=1000000, count=1)])
        with self.assertRaisesRegex(ValueError, "粒径.*µm"):
            calculate(c, self.folder/"blocked.drops")

    def test_rebounds_are_not_terminal_events(self):
        result = self.folder/"rebound.sqlite"
        c = dict(self.config, rows=[dict(diameter=2000, count=24)], duration=0.,
                 interval=.05, end=.25, wall="rebound", velocity=[1., 0., -10.])
        s = calculate(c, result)
        for frame, row in enumerate(s["groups"][0]["inventory"]):
            self.assertEqual(row, [24, 24, 0, 0, 0, 0, 0, 0])
            records = points(result, frame)
            self.assertTrue(np.isnan(records[:, 6]).all())
            self.assertTrue(((records[:, 2] >= .001-1e-12) & (records[:, 2] <= .999+1e-12)).all())

    def test_wall_restitution_is_saved_and_controls_bounce_height(self):
        c = dict(self.config, rows=[dict(diameter=2000, count=24)], duration=0.,
                 dt=.05, interval=.05, end=.05, wall="rebound", velocity=[1., 0., -10.])
        heights = []
        for e in (0., .5, 1.):
            result = self.folder/f"rebound-{e}.drops"
            calculate(dict(c, restitution=e), result)
            s = json.loads(read_result(result, "summary"))
            self.assertEqual(s["restitution"], e)
            self.assertEqual(s["groups"][0]["inventory"][-1], [24, 24, 0, 0, 0, 0, 0, 0])
            heights.append(points(result, 0)[:, 2])
        self.assertTrue(np.any(heights[2]-heights[0] > .01))
        np.testing.assert_allclose(heights[1], (heights[0]+heights[2])/2, atol=1e-12)
        old = self.folder/"default.drops"
        self.assertEqual(calculate(c, old)["restitution"], 1.)
        np.testing.assert_array_equal(points(old, 0)[:, 2], heights[2])
        for e in (-.001, 1.001, math.nan, math.inf, None, True, "0.5"):
            with self.assertRaisesRegex(ValueError, "反発係数"):
                prepare(dict(c, restitution=e))
            with self.assertRaisesRegex(ValueError, "接線減衰"):
                prepare(dict(c, tangential_damping=e))

    def test_inlet_return_is_independent_of_sticky_walls(self):
        c = dict(self.config, rows=[dict(diameter=2000, count=8)], duration=0.,
                 end=.01, dt=.01, velocity=[-2., 0., 0.], wall="stick",
                 restitution=.97, tangential_damping=.09)
        for action in ("escape", "rebound"):
            path = self.folder/(action+".drops")
            calculate(dict(c, inlet_interaction=action), path)
            s = json.loads(read_result(path, "summary"))
            self.assertEqual(s["inlet_interaction"], action)
            rows = list(csv.DictReader(read_result(path, "particles").decode("utf-8-sig").splitlines()))
            inventory = s["groups"][0]["inventory"][-1]
            if action == "escape":
                self.assertEqual(inventory, [8, 0, 0, 0, 0, 0, 0, 8])
                self.assertEqual({(r["status"], r["patch"]) for r in rows}, {("inlet_escape", "inlet")})
            else:
                self.assertEqual(inventory, [8, 8, 0, 0, 0, 0, 0, 0])
                self.assertEqual(s["tangential_damping"], .09)
                self.assertTrue((points(path, 0)[:, 0] > 0).all())
                self.assertEqual({r["status"] for r in rows}, {"active"})
        with self.assertRaisesRegex(ValueError, "入口"):
            prepare(dict(c, inlet_interaction="unknown"))

    def test_unspecified_outlet_is_other_boundary(self):
        result = self.folder/"other.sqlite"
        s = calculate(dict(self.config, outlets=["outletA"], end=2.), result)
        for g in s["groups"]:
            n, live, stuck, other, outside, escaped, returned = g["inventory"][-1]
            self.assertEqual((live, stuck, outside, returned), (0, 0, 0, 0))
            self.assertTrue(0 < other < n)
            self.assertEqual(escaped+other, n)
        self.assertEqual(len(points(result, len(s["times"])-1)), 0)

    def test_invalid_conditions(self):
        for changes in (dict(mode="rate", duration=0.), dict(mode="mass", amount=-1),
                        dict(mode="mass", rows=self.config["rows"][:1]),
                        dict(rows=self.config["rows"]*2), dict(rows=[dict(count=0, diameter=20)]),
                        dict(rho=math.nan), dict(dt=0.), dict(duration=2.), dict(seed=-1),
                        dict(seed=1.5), dict(seed=True),
                        dict(outlets=["inlet"]), dict(outlets=["outletA"]*2)):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                prepare(dict(self.config, **changes))


if __name__ == "__main__":
    unittest.main()
