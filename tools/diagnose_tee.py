"""Reproduce the tee run and isolate time step and near-wall sampling effects."""
import argparse
import csv
import json
import sys
import tempfile
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import track_particles as tr
from droplet_results import calculate, read_result
from finite_wall import inset_patches, sample_inlet


def wall(xyz):
    """Distance and normal axis of the nearest flat wall in the saved VTK tee."""
    x, y, z = xyz.T
    height, left, right = np.float32([.02, .10, .12]).astype(float)
    # At re-entrant edges use only the face whose projection lies on the wall.
    dx = np.where(y > height, np.minimum(x-left, right-x), np.inf)
    dy = np.where((y <= height) & ((x <= left) | (x >= right)), np.minimum(y, height-y), y)
    gaps = np.column_stack((dx, dy, np.minimum(z, height-z)))
    return np.maximum(gaps.min(axis=1), 0.), gaps.argmin(axis=1)


class ProbeFlow(tr.Flow):
    def sample(self, t, xyz):
        u, ok = super().sample(t, xyz)
        if self.variant not in ("normal", "tangent"):
            return u, ok
        gap, axis = wall(xyz)
        rows = np.arange(len(xyz))
        if self.variant == "normal":
            # Sensitivity test only: quadratic instead of linear normal speed
            # across the wall-adjacent cell. Keep the tangential components.
            u[rows, axis] *= np.clip(gap/.0025, 0., 1.)
        elif self.variant == "tangent":
            # Only change tangential drag. Keep the original collision surface
            # and normal speed. Probe one radius inside the fluid if closer.
            ix = np.flatnonzero(gap < self.radius)
            if len(ix):
                q = xyz[ix].copy()
                a = axis[ix]
                r = np.arange(len(q))
                middle = np.array([.11, .01, .01])[a]
                q[r, a] += np.sign(middle-q[r, a])*(self.radius-gap[ix])
                sampled, inside = super().sample(t, q)
                if not inside.all():
                    raise ValueError("Wall probe out of bounds")
                sampled[r, a] = u[ix, a]
                u[ix] = sampled
        return u, ok


@contextmanager
def contact_model(surfaces, summary, radius, variant):
    """Scope the changed inlet sampler to this single-process diagnostic."""
    walls = set(summary["walls"])
    contact = surfaces
    sample = tr.sample_surface
    sampler = sample
    if variant in ("radius", "radius-half", "redraw"):
        inset = inset_patches(surfaces, walls, radius)
        if variant != "redraw":
            contact = inset

        def sampler(mesh, size, rng):
            return sample_inlet(mesh, inset[summary["inlet"]], size, rng, sample)

    with patch.object(tr, "sample_surface", sampler):
        yield tr.Boundaries(contact, walls, set(summary["outlets"]), "rebound")


def save_radius_result(summary, marker, path):
    """Use the GUI recorder and the original display geometry for playback."""
    from check_tee_injection import verify
    config = dict(summary, case=str(marker), workers=1, cell_cache_size=10000,
                  contact_model="finite-radius-mitre")
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as folder:
        temp = Path(folder)/path.name
        calculate(config, temp)
        verify(temp, 239)
        temp.rename(path)
    print(path)


def diagnose(flow, surfaces, summary, index, variant):
    group = summary["groups"][index]
    diameter, count = group["diameter_um"], group["count"]
    dt = summary["dt"] / {"half": 2, "quarter": 4, "radius-half": 2}.get(variant, 1)
    flow.variant, flow.radius = variant, diameter*5e-7
    args = SimpleNamespace(case=Path(summary["case"]), start=0., end=6., dt=dt,
        patch=summary["inlet"], outlet=summary["outlets"], wall=[], seed=summary["seed"]+index,
        count=count, injection_duration=summary["duration"], diameter=diameter*1e-6,
        liquid_density=summary["rho"], gas_density=summary["gas"], gas_viscosity=summary["mu"],
        gravity=summary["gravity"], initial_velocity=summary["velocity"], tau=0.,
        output=None, flow_csv=None, track_interval=.025)
    xyz = np.full((count, 3), np.nan)
    length = np.zeros(count)
    hits = np.zeros(count, dtype=int)
    fate = np.full(count, "active", dtype="U20")
    first = np.full(count, np.nan)
    end = np.zeros(count)

    @contextmanager
    def capture(path, names):
        def record(times, points, ids, status, patch_id=-1):
            if status == "rebounded":
                hits[ids] += 1
                return
            if status != "active":
                fate[ids] = names[patch_id] if status == "escaped" else status
                return
            if np.ndim(times) == 0 and times > 5.00001:
                length[ids] += np.linalg.norm(points-xyz[ids], axis=1)
            gap, _ = wall(points)
            new = np.isnan(first[ids]) & (gap < flow.radius - boundaries.hit_tolerance)
            first[ids[new]] = np.broadcast_to(times, ids.shape)[new]
            xyz[ids] = points
            end[ids] = times
        yield record

    reflect = tr.reflect_outward

    def check_reflection(velocity, normal, restitution, damping):
        before = velocity.copy()
        after = reflect(velocity, normal, restitution, damping)
        vn = np.sum(before*normal, axis=1, keepdims=True)
        # A segment can touch the wall after the normal velocity has turned.
        if not np.allclose(after-before, -2*np.maximum(vn, 0)*normal, rtol=1e-12, atol=1e-15):
            raise ValueError("Unexpected velocity change at the elastic wall")
        return after

    with patch.object(tr, "trajectory_output", capture), patch.object(tr, "reflect_outward", check_reflection), \
            contact_model(surfaces, summary, flow.radius, variant) as boundaries:
        tr.run(args, flow=flow, patches=surfaces, boundaries=boundaries)
    gap, _ = wall(xyz)
    gas, ok = flow.sample(6., xyz)
    if not ok.all():
        raise ValueError("Invalid final probe")
    for i in range(count):
        live = fate[i] == "active"
        yield [variant, diameter, i, fate[i], int(live and length[i] < 1e-6), hits[i],
               first[i], end[i], *xyz[i], gap[i]*1e6, np.linalg.norm(gas[i]), length[i]*1e6]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("variant", choices=["standard", "half", "quarter", "normal", "tangent",
                                            "redraw", "radius", "radius-half", "radius-result"])
    parser.add_argument("--output-dir", type=Path, help="Use a separate directory for a repeat run")
    args = parser.parse_args()
    result = ROOT/"droplet-results/tee-v2606.drops"
    folder = args.output_dir or result.with_suffix("")
    path = folder/("wall-probe-"+args.variant+".csv")
    if args.variant == "radius-result":
        path = (args.output_dir or result.parent)/"tee-v2606-radius.drops"
    if path.exists():
        parser.error(f"{path} exists. Use --output-dir with a new directory.")
    s = json.loads(read_result(result, "summary"))
    if (s["flow_times"] != [239.] or s["gravity"] != [0., 0., 0.] or s["wall"] != "rebound"
            or s["restitution"] != 1 or s["tangential_damping"] != 0 or s["interval"] != .025
            or s["end"] != 6. or s["start"] != 0.):
        raise ValueError("This diagnostic is specific to the six-second tee case")
    marker = result.with_suffix("")/"tee.foam"
    if args.variant == "radius-result":
        return save_radius_result(s, marker, path)
    flow = ProbeFlow(marker, cell_cache_size=10000)
    try:
        surfaces = flow.boundary_surfaces()
        rows = [r for j in range(len(s["groups"])) for r in diagnose(flow, surfaces, s, j, args.variant)]
    finally:
        flow.close()
    folder.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["variant","diameter_um","id","fate","slow","hits","first_below_radius_s",
                         "last_sample_s","x_m","y_m","z_m","wall_gap_um","gas_speed_m_s","path_5_6_um"])
        writer.writerows(rows)
    print(path, "slow", sum(r[4] for r in rows))


if __name__ == "__main__":
    main()
