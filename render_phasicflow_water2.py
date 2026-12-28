#!/usr/bin/env python3
"""Render a coupled phasicFlow / OpenFOAM case as a video: alpha.water and the particles.

Install:   pip install pyvista imageio imageio-ffmpeg

Examples:
    python render_phasicflow_water.py path/to/case                # finds case/VTK
    python render_phasicflow_water.py VTK --list                  # what is in there?
    python render_phasicflow_water.py VTK --preview               # one PNG, to check the look
    python render_phasicflow_water.py VTK -o out.mp4 --fps 30 --view -y
    python render_phasicflow_water.py VTK --water slice --field diameter
    python3 render_phasicflow_water2.py VTK --diameter 1e-4 --water surface --no-geometry --box

The folder holds the output of pFlowToVTK (particles, walls) and of foamToVTK (fluid).
Files are recognised by content: point-only data are particles, a volume mesh with
alpha.water is the fluid, other surfaces are walls. foamToVTK numbers its files by time
step; the real time comes from the .series file, the file header or the TimeValue
field. If none exists, give the solver time step with --fluid-dt.
"""
import argparse
import json
import re
import shutil
import subprocess
import sys
import warnings
from collections import defaultdict
from pathlib import Path

import imageio.v2 as imageio
import numpy as np
import pyvista as pv
import vtk

EXTENSIONS = {".vtk", ".vtp", ".vtu"}
NUMBER = r"\d+(?:\.\d+)?(?:[eE][-+]?\d+)?"
VIEWS = {"iso": (1, -1.4, 0.7), "+x": (1, 0, 0), "-x": (-1, 0, 0),
         "+y": (0, 1, 0), "-y": (0, -1, 0), "+z": (0, 0, 1), "-z": (0, 0, -1)}
UPS = {"x": (1, 0, 0), "y": (0, 1, 0), "z": (0, 0, 1)}


# ---------------------------------------------------------------- finding files
def find_series(root):
    """Return {name: [(time or None, path), ...]} sorted by time, and the .series times."""
    known = {}
    for sfile in root.rglob("*.series"):
        try:
            for entry in json.loads(sfile.read_text())["files"]:
                known[(sfile.parent / entry["name"]).resolve().with_suffix("")] = float(entry["time"])
        except (ValueError, KeyError, TypeError) as err:
            print(f"warning: ignoring {sfile}: {err}", file=sys.stderr)

    groups = defaultdict(list)
    for path in root.rglob("*"):
        if path.suffix.lower() not in EXTENSIONS or not path.is_file():
            continue
        folder, base, time = path.parent.relative_to(root), path.stem, None
        match = re.fullmatch(rf"(.*?)[-_]?({NUMBER})", base)
        # A digit glued to a word ("wall1") is part of the name, not a time.
        if match and (not match[1] or base[len(match[1])] in "-_"):
            base, time = match[1] or "data", float(match[2])
        elif re.fullmatch(NUMBER, path.parent.name) and path.parent != root:
            time, folder = float(path.parent.name), folder.parent
        else:                                # foamToVTK: case_100/internal.vtu
            parts = list(folder.parts)
            for i, part in enumerate(parts):
                match = re.fullmatch(rf"(.+)[-_]({NUMBER})", part)
                if match:
                    parts[i], time = match[1], float(match[2])
            folder = Path(*parts)
        time = known.get(path.resolve().with_suffix(""), time)
        groups[(folder / base).as_posix()].append((time, path))

    for files in groups.values():
        files.sort(key=lambda f: (f[0] is not None, f[0] or 0.0, str(f[1])))
    return dict(sorted(groups.items())), known


def read(path):
    mesh = pv.read(path)
    if isinstance(mesh, pv.MultiBlock):
        mesh = mesh.combine()
    return mesh


def is_geometry(mesh):
    if isinstance(mesh, pv.PolyData):
        return mesh.n_cells > mesh.n_verts
    types = getattr(mesh, "celltypes", np.array([]))
    return bool(np.any(~np.isin(types, [vtk.VTK_EMPTY_CELL, vtk.VTK_VERTEX,
                                        vtk.VTK_POLY_VERTEX])))


def is_volume(mesh):
    if isinstance(mesh, pv.UnstructuredGrid):
        return mesh.n_cells > 0 and mesh.get_cell(0).dimension == 3
    return isinstance(mesh, pv.Grid) and mesh.dimensionality == 3


def classify(groups, alpha):
    particles, geometry, fluid = {}, {}, {}
    for name, files in groups.items():
        for _, path in files:                # the first snapshot may be empty
            mesh = read(path)
            if not mesh.n_points:
                continue
            has_alpha = alpha in mesh.point_data or alpha in mesh.cell_data
            if is_volume(mesh):
                if has_alpha:
                    fluid[name] = files
                else:
                    print(f"note: skipping volume mesh '{name}': no field '{alpha}' "
                          f"(it has: {', '.join(mesh.array_names) or 'none'})")
            elif not is_geometry(mesh):
                particles[name] = files
            elif not has_alpha and "boundary" not in Path(name).parts:
                geometry[name] = files       # OpenFOAM patches are left out
            break
    return particles, geometry, fluid


# ------------------------------------------------------------------------- water
def stored_time(path, known):
    """Physical time of a foamToVTK file, or None."""
    full = path.resolve()
    for p in (full.with_suffix(""), *list(full.parents)[:2]):
        if p in known:
            return known[p]
    for p in (path, *(d.with_name(d.name + ".vtm") for d in list(path.parents)[:2] if d.name)):
        if p.is_file():
            with open(p, "rb") as fh:
                match = re.search(rf"\btime\s*=\s*['\"]?({NUMBER})",
                                  fh.read(2048).decode("latin-1"), re.I)
            if match:
                return float(match[1])
    data = read(path).field_data
    return float(np.ravel(data["TimeValue"])[0]) if "TimeValue" in data else None


def fix_fluid_times(files, known, fluid_dt, particle_times):
    """Replace time-step numbers by physical times."""
    if fluid_dt:
        return [((t or 0.0) * fluid_dt, p) for t, p in files]
    stored = []
    for _, path in files:
        stored.append(stored_time(path, known))
        if stored[-1] is None:
            break
    if stored[-1] is not None:
        return sorted(zip(stored, (p for _, p in files)))
    numbers = [t for t, _ in files]
    if None in numbers:
        return files
    if not particle_times or abs(numbers[-1] - particle_times[-1]) <= 0.05 * particle_times[-1]:
        return files                         # the names already hold the time
    if len(files) == len(particle_times):
        print("warning: the fluid files hold no time; pairing them one by one with the "
              "particle files. Set --fluid-dt if that is wrong.")
        return [(t, p) for t, (_, p) in zip(particle_times, files)]
    sys.exit("error: the fluid files hold only time-step numbers, no time. "
             "Give the solver time step with --fluid-dt.")


def load_water(path, args):
    """Surface to draw: water body, free surface, or a cut plane coloured by alpha."""
    mesh = read(path)
    if args.water == "slice":
        b = np.array(mesh.bounds).reshape(3, 2)
        size = np.ptp(b, axis=1)
        size["xyz".index(args.up)] = np.inf      # no horizontal cut
        axis = int(np.argmin(size))
        if args.view[-1] in "xyz" and args.view[-1] != args.up:
            axis = "xyz".index(args.view[-1])    # face the camera
        origin = b.mean(axis=1)
        origin[axis] = b[axis, 0] + args.slice_pos * (b[axis, 1] - b[axis, 0])
        mesh = mesh.slice(normal=np.eye(3)[axis], origin=origin)
    if args.alpha not in mesh.point_data and args.alpha not in mesh.cell_data:
        print(f"\nwarning: no '{args.alpha}' in {path}; drawing that time without water")
        return pv.PolyData()
    if args.alpha not in mesh.point_data:
        mesh = mesh.cell_data_to_point_data()
    # foamToVTK may store alpha for cells and points under one name: keep only the points
    values = np.array(mesh.point_data[args.alpha])
    mesh.clear_data()
    mesh.point_data[args.alpha] = values
    mesh.GetPointData().SetActiveScalars(args.alpha)
    if args.water == "surface":
        mesh = mesh.contour([args.iso], scalars=args.alpha)
    elif args.water == "volume":
        clip = vtk.vtkTableBasedClipDataSet()    # keeps alpha >= iso
        clip.SetInputData(mesh)
        clip.SetInputArrayToProcess(0, 0, 0, vtk.vtkDataObject.FIELD_ASSOCIATION_POINTS,
                                    args.alpha)
        clip.SetValue(args.iso)
        clip.Update()
        mesh = pv.wrap(clip.GetOutput())
        mesh = to_surface(mesh)
    return mesh


def to_surface(mesh):
    f = vtk.vtkDataSetSurfaceFilter()
    f.SetInputData(mesh)
    f.Update()
    return pv.wrap(f.GetOutput())


def up_axis(root):
    """Opposite of gravity from constant/g, or z."""
    for folder in (root, root.resolve().parent):
        g = folder / "constant" / "g"
        if g.is_file():
            match = re.search(r"value\s+(?:uniform\s+)?\(([^)]*)\)", g.read_text(errors="ignore"))
            try:
                value = np.abs([float(v) for v in match[1].split()])
            except (TypeError, ValueError):
                continue
            if len(value) == 3 and value.any():
                return "xyz"[int(np.argmax(value))]
    return "z"


def file_at(files, time):
    """Latest file not later than `time` (or the first one)."""
    chosen = files[0][1]
    for t, path in files:
        if t is None or t <= time + 1e-5 * abs(time):
            chosen = path
    return chosen


# --------------------------------------------------------------------- particles
def estimate_diameter(points):
    """Median nearest-neighbour distance, for files without a diameter field."""
    if len(points) < 2:
        return 1e-2
    cloud = pv.PolyData(points)
    locator = vtk.vtkStaticPointLocator()
    locator.SetDataSet(cloud)
    locator.BuildLocator()
    ids, dist = vtk.vtkIdList(), []
    for p in points[np.linspace(0, len(points) - 1, min(1000, len(points))).astype(int)]:
        locator.FindClosestNPoints(2, p, ids)
        dist.append(max(np.linalg.norm(points[ids.GetId(i)] - p) for i in range(2)))
    return float(np.median(dist)) or 1e-2


def load_particles(path, field, component, diameter):
    """Return a point cloud with the arrays `_d` (diameter) and `_c` (colour)."""
    mesh = read(path)
    points = np.asarray(mesh.points, dtype=np.float32).reshape(-1, 3)
    keep = np.isfinite(points).all(axis=1)
    cloud = pv.PolyData()
    if not keep.any():
        return cloud
    cloud = pv.PolyData(points[keep])

    if diameter is not None:
        d = np.full(keep.sum(), diameter, np.float32)
    elif "diameter" in mesh.point_data:
        d = np.asarray(mesh.point_data["diameter"], np.float32)[keep]
    elif "radius" in mesh.point_data:
        d = 2 * np.asarray(mesh.point_data["radius"], np.float32)[keep]
    else:
        raise KeyError("no diameter")
    cloud.point_data["_d"] = d

    if field:
        if field not in mesh.point_data:
            raise SystemExit(f"error: field '{field}' is not in {path.name}; "
                             f"available: {', '.join(mesh.point_data.keys()) or 'none'}")
        c = np.asarray(mesh.point_data[field])[keep]
        if c.ndim == 2:
            c = np.linalg.norm(c, axis=1) if component == "mag" else c[:, "xyz".index(component)]
        cloud.point_data["_c"] = c.astype(np.float32)
    return cloud


class ParticleActor:
    """One persistent actor; only its input changes from frame to frame."""

    def __init__(self, plotter, args, lut, n_max):
        self.fast = args.fast
        if self.fast:                        # shaded discs, for millions of particles
            mapper = vtk.vtkPointGaussianMapper()
            mapper.EmissiveOff()
            mapper.SetScaleArray("_r")
            mapper.SetScaleFactor(1.0)
            mapper.SetTriangleScale(1.5)
            mapper.SetSplatShaderCode(
                "//VTK::Color::Impl\n"
                "float d2 = dot(offsetVCVSOutput.xy, offsetVCVSOutput.xy);\n"
                "if (d2 > 1.0) discard;\n"
                "float shade = 0.35 + 0.65 * sqrt(1.0 - d2);\n"
                "ambientColor *= shade; diffuseColor *= shade;\n")
        else:                                # real spheres, instanced
            res = args.resolution or (24 if n_max < 2e4 else 14 if n_max < 2e5 else 8)
            sphere = vtk.vtkSphereSource()
            sphere.SetRadius(0.5)
            sphere.SetThetaResolution(res)
            sphere.SetPhiResolution(res)
            mapper = vtk.vtkGlyph3DMapper()
            mapper.SetSourceConnection(sphere.GetOutputPort())
            mapper.SetScaleModeToScaleByMagnitude()
            mapper.SetScaleArray("_d")
            mapper.OrientOff()
        if lut:
            mapper.SetScalarModeToUsePointFieldData()
            mapper.SelectColorArray("_c")
            mapper.SetLookupTable(lut)
            mapper.UseLookupTableScalarRangeOn()
            mapper.ScalarVisibilityOn()
        else:
            mapper.ScalarVisibilityOff()
        self.mapper, self.actor = mapper, vtk.vtkActor()
        self.actor.SetMapper(mapper)
        prop = self.actor.GetProperty()
        prop.SetColor(pv.Color(args.particle_color).float_rgb)
        prop.SetAmbient(0.25)
        prop.SetDiffuse(0.8)
        prop.SetSpecular(0.0 if self.fast else 0.15)
        prop.SetSpecularPower(20)
        plotter.renderer.AddViewProp(self.actor)

    def update(self, cloud):
        self.actor.SetVisibility(cloud.n_points > 0)
        if cloud.n_points:
            if self.fast:
                cloud.point_data["_r"] = cloud.point_data["_d"] / 2
            self.mapper.SetInputData(cloud)


# -------------------------------------------------------------------------- main
def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("folder", type=Path, help="case folder or its VTK folder")
    p.add_argument("-o", "--output", type=Path, default=Path("phasicflow_water.mp4"),
                   help=".mp4 or .gif (default: %(default)s)")
    p.add_argument("--list", action="store_true", help="list the contents and exit")
    p.add_argument("--preview", nargs="?", type=float, const=float("inf"), metavar="TIME",
                   help="save a single PNG (default: last time) instead of a video")

    g = p.add_argument_group("time")
    g.add_argument("--fps", type=int, default=25)
    g.add_argument("--start", type=float)
    g.add_argument("--end", type=float)
    g.add_argument("--every", type=int, default=1, help="use every Nth snapshot")
    g.add_argument("--dt", type=float, default=1.0,
                   help="multiply particle file numbers by this, if they are indices")
    g.add_argument("--speed", type=float,
                   help="playback speed relative to simulated time (1 = real time); "
                        "default: one video frame per snapshot")

    g.add_argument("--fluid-dt", type=float,
                   help="solver time step; fluid time = number in the file name * this")

    g = p.add_argument_group("water")
    g.add_argument("--water", choices=["volume", "surface", "slice", "none"], default="volume",
                   help="water body, free surface only, vertical cut coloured by alpha, or hidden")
    g.add_argument("--alpha", default="alpha.water", help="field name (default: %(default)s)")
    g.add_argument("--iso", type=float, default=0.5, help="alpha at the water surface")
    g.add_argument("--slice-pos", type=float, default=0.5, help="cut position, 0 to 1")
    g.add_argument("--water-color", default="#2f86d6")
    g.add_argument("--water-opacity", type=float, default=0.35)

    g = p.add_argument_group("particles")
    g.add_argument("--field", help="field used for colour (default: velocity if present; 'none')")
    g.add_argument("--component", choices=["mag", "x", "y", "z"], default="mag",
                   help="for vector fields")
    g.add_argument("--clim", type=float, nargs=2, metavar=("MIN", "MAX"),
                   help="colour range (default: 0.5-99.5 percentile over sampled snapshots)")
    g.add_argument("--cmap", default="YlOrRd")
    g.add_argument("--label", help="colour bar title")
    g.add_argument("--diameter", type=float, help="constant diameter, overrides the file")
    g.add_argument("--particle-color", default="tan", help="when --field none")
    g.add_argument("--resolution", type=int, help="sphere facets (default: by particle count)")
    g.add_argument("--fast", action="store_true",
                   help="draw shaded discs instead of spheres (very many particles)")

    g = p.add_argument_group("geometry")
    g.add_argument("--box", action="store_true", help="draw the outline of the fluid domain")
    g.add_argument("--no-geometry", action="store_true")
    g.add_argument("--geometry-opacity", type=float, default=0.1)
    g.add_argument("--geometry-color", default="slategray")

    g = p.add_argument_group("camera and image")
    g.add_argument("--view", choices=VIEWS, default="iso",
                   help="side the camera looks from; write --view=-y or --view -y")
    g.add_argument("--up", choices=UPS,
                   help="default: against gravity in constant/g, else z")
    g.add_argument("--azimuth", type=float, default=0, help="extra rotation, degrees")
    g.add_argument("--elevation", type=float, default=0, help="extra tilt, degrees")
    g.add_argument("--orbit", type=float, default=0, help="degrees turned over the video")
    g.add_argument("--zoom", type=float, default=1.0)
    g.add_argument("--parallel", action="store_true", help="no perspective")
    g.add_argument("--size", type=int, nargs=2, default=(1920, 1080), metavar=("W", "H"))
    g.add_argument("--background", default="white")
    g.add_argument("--quality", type=int, default=8, help="mp4 quality, 1-10")
    # argparse takes "-y" for an option: join it to --view first
    argv = sys.argv[1:]
    for i in range(len(argv) - 1):
        if argv[i] == "--view" and argv[i + 1] in VIEWS:
            argv[i:i + 2] = [f"--view={argv[i + 1]}"]
            break
    args = p.parse_args(argv)
    if args.every < 1 or args.fps < 1:
        p.error("--every and --fps must be at least 1")
    if args.speed is not None and args.speed <= 0:
        p.error("--speed must be positive")
    if args.output.suffix.lower() not in (".mp4", ".gif"):
        p.error("--output must end in .mp4 or .gif")
    return args


class FfmpegWriter:
    """Pipe raw frames to ffmpeg (from imageio-ffmpeg, else the installed one)."""

    def __init__(self, exe, path, fps, quality, size):
        crf = str(round(38 - 2.4 * min(max(quality, 1), 10)))
        self.process = subprocess.Popen(
            [exe, "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24",
             "-s", f"{size[0]}x{size[1]}", "-r", str(fps), "-i", "-", "-c:v", "libx264",
             "-crf", crf, "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(path)],
            stdin=subprocess.PIPE)

    def append_data(self, image):
        self.process.stdin.write(np.ascontiguousarray(image[..., :3], np.uint8).tobytes())

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.process.stdin.close()
        if self.process.wait() and exc[0] is None:
            sys.exit("error: ffmpeg failed, see its message above")


def find_ffmpeg():
    try:
        import imageio_ffmpeg
        return imageio_ffmpeg.get_ffmpeg_exe()
    except (ImportError, RuntimeError):
        exe = shutil.which("ffmpeg")
    if not exe:
        sys.exit("error: no ffmpeg found. Run 'python3 -m pip install imageio-ffmpeg' or "
                 "'sudo apt install ffmpeg', or write a GIF with -o out.gif")
    return exe


def main():
    args = parse_args()
    ffmpeg = None
    if not args.list and args.preview is None and args.output.suffix.lower() == ".mp4":
        ffmpeg = find_ffmpeg()               # fail now, not after the rendering
    root = args.folder
    if (root / "VTK").is_dir():
        root = root / "VTK"
    if not root.is_dir():
        sys.exit(f"error: no such folder: {root}")
    args.up = args.up or up_axis(root)
    groups, known = find_series(root)
    if not groups:
        sys.exit(f"error: no .vtk/.vtp/.vtu files under {root} (run pFlowToVTK first?)")
    particles, geometry, fluid = classify(groups, args.alpha)
    if args.dt != 1.0:
        for group in (particles, geometry):
            for name, files in group.items():
                group[name] = [(None if t is None else t * args.dt, f) for t, f in files]
    if len(fluid) > 1:
        print(f"note: several fluid meshes, using the longest series: {', '.join(fluid)}")
        name = max(fluid, key=lambda n: len(fluid[n]))
        fluid = {name: fluid[name]}
    p_times = sorted({t for files in particles.values() for t, _ in files if t is not None})
    fluid = {n: fix_fluid_times(f, known, args.fluid_dt, p_times) for n, f in fluid.items()}
    if not fluid and args.water != "none":
        print(f"warning: no volume mesh with '{args.alpha}' found; drawing without water")

    if args.list:
        for kind, found in (("fluid", fluid), ("particles", particles), ("geometry", geometry)):
            for name, files in found.items():
                times = [t for t, _ in files if t is not None]
                span = f"t = {times[0]:g} ... {times[-1]:g}" if times else "static"
                mesh = read(files[-1][1])
                print(f"{kind:9}  {name}: {len(files)} file(s), {span}, "
                      f"{mesh.n_points} points in the last one")
                print(f"{'':11}fields: {', '.join(mesh.array_names) or 'none'}")
        return
    if args.no_geometry:
        geometry = {}
    if args.water == "none":
        fluid = {}

    # --- which times to draw
    source = particles or fluid or geometry
    if not source:
        sys.exit("error: nothing to draw")
    times = sorted({t for files in source.values() for t, _ in files if t is not None}) or [0.0]
    f_times = [t for files in fluid.values() for t, _ in files if t is not None]
    if particles and len(f_times) > 1 and len(times) > 1:      # finer series, common range
        first, last = max(times[0], f_times[0]), min(times[-1], f_times[-1])
        tol = 1e-5 * abs(last)
        times = [t for t in max(times, f_times, key=len) if first - tol <= t <= last + tol]
        if not times:
            sys.exit(f"error: particles (t = {p_times[0]:g} ... {p_times[-1]:g}) and fluid "
                     f"(t = {f_times[0]:g} ... {f_times[-1]:g}) do not overlap in time")
    times = [t for t in times if (args.start is None or t >= args.start)
             and (args.end is None or t <= args.end)][::args.every]
    if not times:
        sys.exit("error: no snapshots between --start and --end")

    # --- sample snapshots for field, diameter, colour range and bounds
    sampled = [times[i] for i in np.unique(np.linspace(0, len(times) - 1, 25).astype(int))]
    field = args.field
    if field is None:
        names = {n for files in particles.values()
                 for n in read(file_at(files, times[-1])).point_data.keys()}
        field = "velocity" if "velocity" in names else None
    elif field.lower() == "none":
        field = None

    diameter = {name: args.diameter for name in particles}
    values, lows, highs, n_max = [], [], [], 0
    for name, files in particles.items():
        for path in dict.fromkeys(file_at(files, t) for t in sampled):
            try:
                cloud = load_particles(path, field, args.component, diameter[name])
            except KeyError:
                diameter[name] = estimate_diameter(np.asarray(read(path).points))
                print(f"note: '{name}' has no diameter field; using {diameter[name]:.4g} from "
                      "the particle spacing (set --diameter to change it)")
                cloud = load_particles(path, field, args.component, diameter[name])
            if not cloud.n_points:
                continue
            n_max = max(n_max, cloud.n_points)
            pad = float(cloud["_d"].max()) / 2
            lows.append(cloud.points.min(axis=0) - pad)
            highs.append(cloud.points.max(axis=0) + pad)
            if field:
                values.append(cloud["_c"][np.isfinite(cloud["_c"])])
    for files in geometry.values():
        for path in dict.fromkeys(file_at(files, t) for t in sampled):
            b = np.array(read(path).bounds).reshape(3, 2)
            lows.append(b[:, 0])
            highs.append(b[:, 1])
    outline = None
    for files in fluid.values():
        b = np.array(read(files[0][1]).bounds)
        outline = pv.Box(b).extract_feature_edges()
        lows.append(b[::2])
        highs.append(b[1::2])
    if not lows:
        sys.exit("error: the selected snapshots are empty")
    low, high = np.min(lows, axis=0), np.max(highs, axis=0)

    # --- scene
    width, height = (int(s) // 2 * 2 for s in args.size)      # H.264 needs even sizes
    scale = height / 1080
    plotter = pv.Plotter(off_screen=True, window_size=(width, height))
    plotter.set_background(args.background)
    text_color = "black" if sum(pv.Color(args.background).float_rgb) > 1.5 else "white"

    def add_bar(table, title, x):
        bar = vtk.vtkScalarBarActor()
        bar.SetLookupTable(table)
        bar.SetTitle(title + "\n ")
        bar.SetNumberOfLabels(5)
        bar.SetLabelFormat("%.3g")
        bar.UnconstrainedFontSizeOn()
        for prop, size in ((bar.GetTitleTextProperty(), 26), (bar.GetLabelTextProperty(), 24)):
            prop.SetColor(pv.Color(text_color).float_rgb)
            prop.SetFontSize(max(8, int(size * scale)))
            prop.ItalicOff()
            prop.BoldOff()
            prop.ShadowOff()
        bar.SetPosition(x, 0.2)
        bar.SetWidth(0.14)
        bar.SetHeight(0.6)
        bar.SetMaximumWidthInPixels(int(260 * scale))
        bar.SetBarRatio(0.15)
        plotter.renderer.AddViewProp(bar)

    lut = None
    if field and values:
        if args.clim:
            clim = args.clim
        else:
            clim = [float(v) for v in np.percentile(np.concatenate(values), [0.5, 99.5])]
        if clim[1] <= clim[0]:
            clim = [clim[0], clim[0] + (abs(clim[0]) or 1.0) * 1e-3]
        lut = pv.LookupTable(args.cmap, n_values=256)
        lut.scalar_range = clim
        suffix = "" if args.component == "mag" else f" {args.component}"
        title = args.label or ("velocity magnitude [m/s]" if field == "velocity" and not suffix
                               else field + suffix)
        add_bar(lut, title, 0.84)

    water_mapper, water_path = None, None
    if fluid:
        if args.box:
            plotter.add_mesh(outline, color=text_color, line_width=1, opacity=0.4)
        water_mapper, actor = vtk.vtkPolyDataMapper(), vtk.vtkActor()
        water_mapper.ScalarVisibilityOff()
        actor.SetMapper(water_mapper)
        prop = actor.GetProperty()
        if args.water == "slice":
            alpha_lut = pv.LookupTable("Blues", n_values=256)
            alpha_lut.scalar_range = (0, 1)
            water_mapper.SetLookupTable(alpha_lut)
            water_mapper.UseLookupTableScalarRangeOn()
            water_mapper.SetScalarModeToUsePointFieldData()
            water_mapper.SelectColorArray(args.alpha)
            water_mapper.ScalarVisibilityOn()
            prop.LightingOff()
            add_bar(alpha_lut, args.alpha, 0.03)
        else:
            prop.SetColor(pv.Color(args.water_color).float_rgb)
            prop.SetOpacity(args.water_opacity)
            prop.SetSpecular(0.3)
        plotter.renderer.AddViewProp(actor)

    actors = {name: ParticleActor(plotter, args, lut, n_max) for name in particles}
    walls = {}
    for name in geometry:
        mapper, actor = vtk.vtkPolyDataMapper(), vtk.vtkActor()
        mapper.ScalarVisibilityOff()
        actor.SetMapper(mapper)
        prop = actor.GetProperty()
        prop.SetColor(pv.Color(args.geometry_color).float_rgb)
        prop.SetOpacity(args.geometry_opacity)
        plotter.renderer.AddViewProp(actor)
        walls[name] = [mapper, None]
    if (geometry and args.geometry_opacity < 1) or (fluid and args.water_opacity < 1):
        plotter.enable_depth_peeling(8)
        plotter.render_window.SetMultiSamples(0)     # MSAA + peeling hides transparent objects
        with warnings.catch_warnings():              # headless VTK picks SSAA instead
            warnings.simplefilter("ignore")
            plotter.enable_anti_aliasing("fxaa")

    label = vtk.vtkTextActor()
    label.GetPositionCoordinate().SetCoordinateSystemToNormalizedViewport()
    label.SetPosition(0.03, 0.93)
    label.GetTextProperty().SetFontSize(max(10, int(34 * scale)))
    label.GetTextProperty().SetColor(pv.Color(text_color).float_rgb)
    plotter.renderer.AddViewProp(label)

    # --- camera: fixed, framing everything that happens during the video
    direction, up = np.array(VIEWS[args.view], float), np.array(UPS[args.up], float)
    if args.view == "iso":                                # rotate the iso view with --up
        direction = np.array({"z": (1, -1.4, 0.7), "x": (0.7, 1, -1.4), "y": (0.8, 0.6, 1.5)}[args.up])
    if abs(direction @ up) > 0.99 * np.linalg.norm(direction):
        up = np.roll(up, 1)                               # looking along the up axis
    center, camera = (low + high) / 2, plotter.camera
    camera.focal_point = center
    camera.position = center + direction
    camera.up = up
    bounds = np.column_stack([low, high]).ravel()
    camera.parallel_projection = args.parallel
    camera.Azimuth(args.azimuth)
    camera.Elevation(args.elevation)
    camera.OrthogonalizeViewUp()
    plotter.renderer.ResetCamera(bounds)
    if not args.orbit:                                    # fit the box, clear of the colour bars
        matrix = pv.array_from_vtkmatrix(
            camera.GetCompositeProjectionTransformMatrix(width / height, -1, 1))
        corners = np.array([[x, y, z, 1] for x in bounds[:2] for y in bounds[2:4]
                            for z in bounds[4:]]) @ matrix.T
        extent = np.abs(corners[:, :2] / corners[:, 3:]).max(axis=0)
        camera.Zoom(min(0.66 / extent[0], 0.88 / extent[1]))
    camera.Zoom(args.zoom)
    if args.orbit:                                        # turn about the up axis exactly
        camera.up = up

    decimals = 0
    while decimals < 6 and any(abs(round(t, decimals) - t) > 1e-9 for t in times):
        decimals += 1

    def draw(time):
        nonlocal water_path
        for files in fluid.values():
            path = file_at(files, time)
            if path != water_path:
                water_mapper.SetInputData(load_water(path, args))
                water_path = path
        for name, files in particles.items():
            actors[name].update(load_particles(file_at(files, time), field,
                                               args.component, diameter[name]))
        for name, files in geometry.items():
            path = file_at(files, time)
            if walls[name][1] != path:                    # static walls are read once
                surface = to_surface(read(path))
                walls[name][0].SetInputData(surface)
                walls[name][1] = path
        label.SetInput(f"t = {time:.{decimals}f} s")

    def grab():
        plotter.renderer.ResetCameraClippingRange()
        plotter.render()
        return plotter.screenshot(return_img=True)

    # --- output
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.preview is not None:
        time = min(times, key=lambda t: abs(t - min(args.preview, times[-1])))
        draw(time)
        png = args.output.with_suffix(".png")
        plotter.show(auto_close=False)
        imageio.imwrite(png, grab())
        print(f"saved {png} (t = {time:g})")
        return

    if args.speed:
        count = int(round((times[-1] - times[0]) / args.speed * args.fps)) + 1
        wanted = times[0] + np.arange(count) * args.speed / args.fps
        index = np.clip(np.searchsorted(times, wanted + 1e-9, side="right") - 1, 0, None)
        frames = [times[i] for i in index]
    else:
        frames = times

    if args.output.suffix.lower() == ".gif":
        writer = imageio.get_writer(args.output, mode="I", duration=1000 / args.fps, loop=0)
    else:
        writer = FfmpegWriter(ffmpeg, args.output, args.fps, args.quality, (width, height))
    print(f"{len(frames)} frames, up to {n_max} particles, {width}x{height} -> {args.output}")
    plotter.show(auto_close=False)
    previous, image = None, None
    with writer:
        for i, time in enumerate(frames, 1):
            if time != previous:
                draw(time)
            if time != previous or args.orbit:
                image = grab()
            writer.append_data(image)
            previous = time
            if args.orbit and len(frames) > 1:
                camera.Azimuth(args.orbit / (len(frames) - 1))
            print(f"\r{i}/{len(frames)}  t = {time:g}   ", end="", flush=True)
    plotter.close()
    print(f"\nsaved {args.output}  ({len(frames) / args.fps:.1f} s)")


if __name__ == "__main__":
    main()
