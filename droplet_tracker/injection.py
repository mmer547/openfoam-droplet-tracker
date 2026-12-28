"""Internal injection regions and placement previews in OpenFOAM coordinates (m)."""
import math


def validate_source(source):
    """Check only geometry here so the form can be validated without VTK or NumPy."""
    def finite(x):
        return type(x) in (int, float) and math.isfinite(x)

    def vector(key, label):
        v = source.get(key)
        if not isinstance(v, (list, tuple)) or len(v) != 3 or not all(map(finite, v)):
            raise ValueError(f"{label}には有限の3成分を指定してください。")
        return v

    def length(key, label):
        value = source.get(key)
        if not finite(value) or value <= 0:
            raise ValueError(f"{label}には正の有限値を指定してください。")

    if not isinstance(source, dict):
        raise ValueError("投入領域の設定が不正です。")
    shape = source.get("shape")
    if shape == "inlet":
        return
    if shape not in ("point", "line", "ring", "disk", "shell", "sphere", "rectangle", "box"):
        raise ValueError("投入形状を選択してください。")
    origin = vector("center", "投入位置")
    if shape in ("line", "box"):
        end = vector("end", "終点")
        if not math.dist(origin, end):
            raise ValueError("始点と終点には異なる位置を指定してください。")
        if shape == "box" and any(a == b for a, b in zip(origin, end)):
            raise ValueError("直方体の各辺の長さを正にしてください。")
    if shape in ("ring", "disk", "shell", "sphere"):
        length("radius", "半径")
    if shape in ("ring", "disk", "rectangle"):
        norm = math.hypot(*vector("normal", "法線方向"))
        if not math.isfinite(norm) or not norm:
            raise ValueError("法線方向には長さが正の有限なベクトルを指定してください。")
    if shape == "rectangle":
        length("width", "幅")
        length("height", "高さ")
        if not finite(source.get("angle", 0)):
            raise ValueError("回転角を確認してください。")


def sample_source(source, count, seed):
    """Draw a uniform length, area or volume sample, with a count-independent prefix."""
    import numpy as np
    validate_source(source)
    shape = source["shape"]
    if shape == "inlet":
        raise ValueError("入口の投入点は境界面から生成してください。")
    center = np.asarray(source["center"], dtype=float)
    rng = np.random.default_rng(seed)
    if shape == "point":
        return np.tile(center, (count, 1))
    if shape in ("line", "box"):
        f = rng.random((count, 1 if shape == "line" else 3))
        return center + f*(source["end"]-center)
    if shape in ("sphere", "shell"):
        r = rng.random((count, 3 if shape == "sphere" else 2))
        z = 2*r[:, 0]-1
        theta = (2*math.pi)*r[:, 1]
        radial = np.sqrt(1-z*z)
        unit = np.column_stack([radial*np.cos(theta), radial*np.sin(theta), z])
        if shape == "sphere":
            unit *= np.cbrt(r[:, 2:])
        return center + source["radius"]*unit

    # Match the viewer's local axes, including tie breaking in X, Y, Z order.
    n = np.asarray(source["normal"], dtype=float) / math.hypot(*source["normal"])
    i = np.argmin(abs(n))
    u = np.eye(3)[i] - n[i]*n
    u /= np.linalg.norm(u)
    v = np.cross(n, u)
    r = rng.random((count, 2))
    if shape == "rectangle":
        angle = math.radians(source.get("angle", 0))
        c, s = math.cos(angle), math.sin(angle)
        u, v = c*u+s*v, c*v-s*u
        x, y = np.hsplit((r-.5)*[source["width"], source["height"]], 2)
    else:
        theta = (2*math.pi)*r[:, :1]
        radius = source["radius"]
        if shape == "disk":
            radius = radius*np.sqrt(r[:, 1:])
        x, y = radius*np.cos(theta), radius*np.sin(theta)
    return center + x*u + y*v


def source_seeds(source, count, seed, flow, patches, walls, radius):
    """Classify actual injection points on the static mesh, without hiding losses by redrawing."""
    import numpy as np
    import vtk
    xyz = sample_source(source, count, seed)
    if not np.isfinite(xyz).all():
        raise ValueError("投入位置が数値範囲を超えています。")
    # Coincident releases only need one cell search and one wall distance test.
    check = xyz[:1] if source["shape"] == "point" else xyz
    inside = np.zeros(len(check), dtype=bool)
    for first in range(0, len(check), 8192):
        batch = slice(first, first+8192)
        _, inside[batch] = flow.sample(flow.times[0], check[batch])
    overlap = np.zeros(len(check), dtype=bool)
    if walls and radius > 0 and inside.any():
        joined = vtk.vtkAppendPolyData()
        for name in sorted(walls):
            joined.AddInputData(patches[name])
        joined.Update()
        locator = vtk.vtkStaticCellLocator()
        locator.SetDataSet(joined.GetOutput())
        locator.BuildLocator()
        closest, cell = [0.]*3, vtk.vtkGenericCell()
        near, sub, dist2 = vtk.reference(0), vtk.reference(0), vtk.reference(0.)
        for i in np.flatnonzero(inside):
            if locator.FindClosestPointWithinRadius(check[i], radius, closest, cell, near, sub, dist2):
                overlap[i] = float(dist2) < radius**2
    return xyz, np.broadcast_to(~inside, (count,)), np.broadcast_to(overlap, (count,))


class Placement:
    """Reuse one static mesh while dragging a cutting plane, independently of saved results."""
    def __init__(self, marker, engine):
        from track_particles import Flow
        if engine not in ("vtk", "cell", "parcel"):
            raise ValueError("追跡方法が不正です。")
        self.flow = Flow(marker)
        self.patches = self.flow.boundary_surfaces(geometry_only=True)
        bounds = [p.GetBounds() for p in self.patches.values() if p.GetNumberOfPolys()]
        if not bounds:
            raise ValueError("ケースの境界面がありません。")
        self.bounds = [(max if i % 2 else min)(axis) for i, axis in enumerate(zip(*bounds))]
        self.engine = engine
        self.time = self.grid = None

    def load_sampler(self):
        # Do not load the cellPoint export just to display the apparatus.
        from track_particles import CellPointFlow
        if self.engine != "vtk" and not isinstance(self.flow, CellPointFlow):
            flow = CellPointFlow(self.flow.marker)
            self.patches = flow.boundary_surfaces()
            self.flow = flow

    def display_time(self, data):
        times = self.flow.times
        if len(times) == 1 or data.get("start") is None:
            return float(times[0])
        start = data["start"]
        if not math.isfinite(start):
            raise ValueError("開始時刻を確認してください。")
        return float(max(times[0], min(start, times[-1])))

    def geometry(self, data):
        from .droplet_results import surface_data
        return dict(geometry=surface_data(self.patches), bounds=self.bounds, time=self.display_time(data))

    def velocity_grid(self, time):
        """Interpolate velocity vectors before taking magnitudes, including transient cases."""
        import numpy as np
        import vtk
        from vtk.util.numpy_support import numpy_to_vtk
        if self.time != time:
            self.load_sampler()
            flow = self.flow
            j = int(np.searchsorted(flow.times, time))
            mesh = flow.field(j) if self.engine == "vtk" else flow.sampler.locator.GetDataSet()
            grid = vtk.vtkUnstructuredGrid()
            grid.CopyStructure(mesh)
            u = flow.values(j)
            if j and time != flow.times[j]:
                weight = (time-flow.times[j-1])/(flow.times[j]-flow.times[j-1])
                u = weight*u + (1-weight)*flow.values(j-1)
            vectors = numpy_to_vtk(u, deep=True)
            vectors.SetName("U")
            grid.GetPointData().SetVectors(vectors)
            self.time, self.grid = time, grid
        return self.grid

    def slice(self, data):
        """Probe |U| [m/s] at pixel centres, X then Y then Z, skipping the fixed axis."""
        import numpy as np
        import vtk
        from vtk.util.numpy_support import vtk_to_numpy
        axis, pos = data["axis"], data["position"]
        if (type(axis) is not int or axis not in (0, 1, 2) or
                not self.bounds[2*axis] <= pos <= self.bounds[2*axis+1]):
            raise ValueError("断面位置を装置の範囲内で指定してください。")
        x, y = [i for i in range(3) if i != axis]
        span = np.subtract(self.bounds[1::2], self.bounds[::2])
        if min(span[x], span[y]) <= 0:
            raise ValueError("断面の幅と高さを確認してください。")
        width, height = [max(16, round(240*span[i]/max(span[x], span[y]))) for i in (x, y)]
        dimensions = [1, 1, 1]
        dimensions[x], dimensions[y] = width, height
        spacing = span/dimensions
        origin = self.bounds[::2]+spacing/2
        spacing[axis], origin[axis] = 1., pos
        image = vtk.vtkImageData()
        image.SetDimensions(dimensions)
        image.SetOrigin(origin)
        image.SetSpacing(spacing)
        time = self.display_time(data)
        probe = vtk.vtkProbeFilter()
        probe.SetSourceData(self.velocity_grid(time))
        probe.SetInputData(image)
        probe.ComputeToleranceOff()
        probe.SetTolerance(0.)
        probe.Update()
        samples = probe.GetOutput().GetPointData()
        velocity = vtk_to_numpy(samples.GetArray("U"))
        speed = np.linalg.norm(velocity.astype(float), axis=1)
        valid = vtk_to_numpy(samples.GetArray("vtkValidPointMask")).astype(bool)
        values = speed.astype(object)
        values[~valid | ~np.isfinite(speed)] = None
        return dict(width=width, height=height, values=values.tolist(), time=time, steady=self.flow.steady)

    def preview(self, config):
        import numpy as np
        from track_particles import sample_surface, wall_names
        from .droplet_results import checked_seed, injection_groups
        from .finite_wall import inset_patches, sample_inlet
        base_seed = checked_seed(config["seed"], generate=True)
        self.load_sampler()
        sources = config.get("sources", [dict(shape="inlet")])
        inlet = config.get("inlet")
        walls = wall_names(self.flow.marker) - {inlet, *config.get("outlets", [])}
        model = config.get("contact_model", "radius-slide") if self.engine == "vtk" and walls else "point"
        # Density only affects the number of points when converting a mass to individual drops.
        if not any(s.get("track_all") for s in config.get("sources", [config])):
            config = dict(config, rho=1.)
        result = []
        for i, group in enumerate(injection_groups(config)):
            index = group.get("source", 0)
            source = sources[index]
            d, count = group["diameter_um"], group["count"]
            n = min(count, 100_000)
            seed = base_seed+i
            radius = d*1e-6/2 if model not in ("point", "point-slide") else 0.
            if not n:
                result.append(dict(source=index, diameter_um=d, count=0, checked=0, points=[],
                                   outside=0, overlap=0))
                continue
            if source["shape"] == "inlet":
                if inlet not in self.patches:
                    raise ValueError("投入する入口を指定してください。")
                mesh = self.patches[inlet]
                rng = np.random.default_rng(seed)
                if radius and n:
                    inset = inset_patches(self.patches, walls, radius, faceted=model != "finite-radius-mitre")
                    xyz = sample_inlet(mesh, inset[inlet], n, rng, sample_surface)
                else:
                    xyz = sample_surface(mesh, n, rng)
                outside = overlap = np.zeros(n, dtype=bool)
            else:
                xyz, outside, overlap = source_seeds(source, n, seed, self.flow, self.patches, walls, radius)
            status = outside + 2*overlap
            # Keep rejected points visible even for very sparse errors in a large sample.
            shown = np.r_[np.flatnonzero(status), np.flatnonzero(status == 0)][:2000]
            points = np.column_stack((xyz[shown], status[shown])).ravel().tolist()
            result.append(dict(source=index, diameter_um=d, count=count, checked=n, points=points,
                               outside=int(outside.sum()), overlap=int(overlap.sum())))
        return dict(groups=result, seed=base_seed)
