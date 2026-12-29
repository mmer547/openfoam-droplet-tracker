"""Replay earlier C hits using only short chords on the same frozen trajectory."""
import argparse
import sys
from contextlib import closing
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from benchmark_wilson import CellPointFlow, NU, RE, RHO, contact_surfaces, injection
from compare_wilson import read_tracks, step_index
from track_particles import droplet_relaxation, relaxation_step


def replay(flow, boundary, seed, diameter, dt, contact_time):
    """Check A's whole chords up to C's hit, without calling the curved solver."""
    t = 0.
    x = seed[None, :]
    v = np.array([[0., 0., -NU*RE/.0103]])
    g = np.array([0., 0., -9.81])*(1-RHO/(770*RHO))
    while t < contact_time:
        h = (t+dt)-t
        gas, valid = flow.sample(t, x)
        if not valid[0]:
            raise ValueError("Outside the mesh before contact")
        tau = droplet_relaxation(gas-v, diameter, 770*RHO, RHO, RHO*NU)
        end, speed = relaxation_step(x, v, gas, tau, g, h)
        if boundary.first_faces(x, end)[0][0] >= 0:
            raise ValueError("Unexpected earlier chord intersection")
        if t+h >= contact_time:
            break
        t += h
        x, v = end, speed

    target = gas + tau*g
    for n in (256, 4096):
        s = np.linspace(0., h, n+1)[:, None]
        path = x + s*target - tau*np.expm1(-s/tau)*(v-target)
        faces, fraction = boundary.first_faces(path[:-1], path[1:])
        hits = np.flatnonzero(faces >= 0)
        if not len(hits):
            raise ValueError(f"No crossing in {n} subsegments")
        j = hits[0]
        face = faces[j]
        if boundary.names[boundary.patch_ids[face]] != "bend":
            raise ValueError("Expected bend contact")
        normal = boundary.normals[face]
        distance = (path-boundary.face_origins[face]) @ (normal/np.linalg.norm(normal))
        hit_time = t + (j+fraction[j])*h/n
        point = path[j] + fraction[j]*(path[j+1]-path[j])
        yield n, hit_time, point, distance[[0, -1]].max(), distance.max()


def check(case, output, st, step):
    seeds, ids, diameter = injection(case, st)
    dt = step*1e-6

    def load(method):
        with (output/f"s{st}_h{step:g}_{method}.csv").open(newline="") as stream:
            return read_tracks(stream, seeds)

    a, c = load("A"), load("C")
    earlier = (c.patch == "bend") & (step_index(c.time, step) < step_index(a.time, step))
    if not earlier.any():
        return
    with closing(CellPointFlow(case/"wilson.foam")) as flow:
        _, boundary = contact_surfaces(flow, diameter)
        for i in np.flatnonzero(earlier):
            for n, hit, point, edge, peak in replay(flow, boundary, seeds[i], diameter, dt, c.time[i]):
                dt_ns = (hit-c.time[i])*1e9
                dx_nm = np.linalg.norm(point-c.xyz[i])*1e9
                print(ids[i], n, (a.time[i]-c.time[i])*1e3,
                      np.linalg.norm(a.xyz[i]-c.xyz[i])*1e3, dt_ns, dx_nm, edge*1e9, peak*1e9)
                if n == 4096 and (abs(dt_ns) > .01 or dx_nm > .01):
                    raise ValueError(f"Subdivided intersection disagrees with C for seed {ids[i]}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--st", type=int, choices=(11, 26), required=True)
    parser.add_argument("--step", type=float, choices=(40, 20, 10, 5, 2.5), required=True)
    args = parser.parse_args()
    print("seed_id subdivisions A-C_ms separation_mm dt_from_C_ns dx_from_C_nm max_endpoint_nm peak_nm")
    check(args.case, args.output, args.st, args.step)
