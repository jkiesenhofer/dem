#!/usr/bin/env python3
"""
render_phasicflow.py - render phasicFlow results with PyVista: particles as true-size
glossy spheres (coloured by speed), the wall geometry as transparent, reflective glass,
and optionally water (alpha.water >= 0.5) and air (alpha.air >= 0.5) from the matching
OpenFOAM output as glass bodies. White background.

Inputs (from pFlowToVTK and foamToVTK; .vtk, .vtu or .vtm):
    particles   particles-<n>.vtk  (point data: diameter, velocity, ...)
    --surface   surface-<n>.vtk    (wall geometry)
    --fluid     OpenFOAM case output holding alpha.air (optional; must be the same case)

Install once (in the same Python you run it with):
    python3 -m pip install pyvista

Run:
    python3 render_phasicflow.py particles-400.vtk --fluid internal.vtu --phases alpha.water
    python3 render_phasicflow.py particles-400.vtk --surface surface-780.vtk
    python3 render_phasicflow.py particles-400.vtk --surface surface-780.vtk --fluid case_400.vtm --no-window

Every time step (one PNG each), e.g.:
    for f in VTK/particles-*.vtk; do python3 render_phasicflow.py "$f" --surface VTK/surface-780.vtk --no-window; done

In the 3D window: drag to rotate, scroll to zoom, shift-drag to pan, q to close.
"""
import argparse
import os
import re
import sys

try:
    import numpy as np
    import pyvista as pv
except ImportError:
    sys.exit("PyVista is not installed for the Python running this script:\n  %s\n"
             "Install it for exactly that Python with:\n  \"%s\" -m pip install pyvista"
             % (sys.executable, sys.executable))

# ------------------------------------------------------------------ settings
UP_AXIS = "z"                  # simulation axis that points up (gravity opposite)
DIAMETER_FIELD = "diameter"
VELOCITY_FIELD = "velocity"
COLOR_BY_SPEED = True          # False: all particles in PARTICLE_COLOR
PARTICLE_COLOR = "#e07b00"
PARTICLE_CMAP = "viridis"
PARTICLE_ROUGHNESS = 0.2       # glossy plastic look (0 = mirror, 1 = matte)

WALL_COLOR = "#dfeeff"
WALL_OPACITY = 0.12            # 0 = invisible, 1 = opaque
WALL_EDGES = True              # thin dark lines along the geometry's edges

INTERFACE_ONLY = True          # True: only the phase surface (field = level) inside the domain,
                               # no faces on the domain boundary; False (or --closed): closed bodies
FLUID_PHASES = [               # drawn from --fluid; remove a line to leave that phase out
    # field          level  colour     opacity  legend colour (readable on white)
    ("alpha.water",  0.5,  "#4a94ec",  0.35,   "#2b6cb0"),
    ("alpha.air",    0.5,  "#ffffff",  0.25,   "#5b6770"),
    ("alpha.solid",  0.5,  "#ff8c1a",  0.60,   "#b35400"),   # skipped if the file has none
]

METALLIC = 1.0                 # glass parts: 1 = mirror-like reflections
ROUGHNESS = 0.03
LIGHT_STRENGTH = 1.35          # brightness of the diffuse light dome
BACKGROUND = "white"
IMAGE_SIZE = (1200, 1500)
ELEVATION = 20                 # camera height above the horizontal, degrees
AZIMUTH = 35                   # camera turn around the vertical axis, degrees
# ---------------------------------------------------------------------------


def studio_environment(n=128):
    """HDR cube map of a diffuse light dome (+Y up): brightness changes only smoothly
    with height, so there are no lamps, streaks or cube edges to see in reflections."""
    yy, xx = np.meshgrid(np.linspace(1, -1, n), np.linspace(-1, 1, n), indexing="ij")
    length = np.sqrt(xx ** 2 + yy ** 2 + 1)
    zenith = np.array([1.0, 1.0, 1.0])
    ground = np.array([0.16, 0.16, 0.17])

    def dome(height):              # height: -1 = straight down, 1 = straight up
        t = ((height + 1) / 2)[..., None]
        t = t * t * (3 - 2 * t)
        return (ground + (zenith - ground) * t) * LIGHT_STRENGTH

    side = dome(yy / length)
    top, bottom = dome(1 / length), dome(-1 / length)

    image_class = getattr(pv, "ImageData", None) or pv.UniformGrid   # name before PyVista 0.43
    tex = pv.Texture()
    tex.MipmapOn()
    tex.InterpolateOn()
    tex.CubeMapOn()
    for i, img in enumerate((side, side, top, bottom, side, side)):
        face = image_class(dimensions=(n, n, 1))
        face.point_data["rgb"] = img.reshape(-1, 3).astype(np.float32)
        face.point_data.active_scalars_name = "rgb"
        tex.SetInputDataObject(i, face)
    return tex


def _leaves(block):
    for item in block:
        if isinstance(item, pv.MultiBlock):
            yield from _leaves(item)
        elif item is not None:
            yield item


def read_any(path, want_volume=False):
    """Read .vtk/.vtu/.vtp/.vtm. A multi-block is merged into one dataset; with
    want_volume, only its volume mesh ('internal' block of foamToVTK) is kept."""
    if not os.path.isfile(path):
        sys.exit("File not found: %s" % os.path.abspath(path))
    data = pv.read(path)
    if not isinstance(data, pv.MultiBlock):
        return data
    if want_volume and "internal" in data.keys() and data["internal"] is not None:
        data = data["internal"]
        if not isinstance(data, pv.MultiBlock):
            return data
    parts = [b for b in _leaves(data) if b.n_points]
    if want_volume:
        parts = [b for b in parts if isinstance(b, pv.UnstructuredGrid) and b.n_cells]
    if not parts:
        sys.exit("No data found in %s. Is its folder of the same name next to it?" % path)
    return parts[0] if len(parts) == 1 else pv.MultiBlock(parts).combine(merge_points=False)


def outer_surface(mesh):
    """Outer surface as triangles (works on old and new PyVista)."""
    try:
        surf = mesh.extract_surface(algorithm="dataset_surface")
    except TypeError:
        surf = mesh.extract_surface()
    return surf.triangulate().clean()


def file_time(path):
    """Simulation time from a legacy pFlowToVTK header ('vtk file for time : 0.04')."""
    try:
        with open(path, "rb") as f:
            f.readline()
            m = re.search(rb"time\s*:\s*([-+0-9.eE]+)", f.readline())
        return float(m.group(1)) if m else None
    except OSError:
        return None


def to_screen_up(mesh):
    """Rotate so that UP_AXIS points up on screen (+y), keeping a right-handed frame."""
    if UP_AXIS == "z":
        return mesh.rotate_x(-90, point=(0, 0, 0), inplace=False)
    if UP_AXIS == "x":
        return mesh.rotate_z(90, point=(0, 0, 0), inplace=False)
    return mesh


def glass(pl, mesh, color, opacity):
    actor = pl.add_mesh(mesh, color=color, opacity=opacity, pbr=True, metallic=METALLIC,
                        roughness=ROUGHNESS, smooth_shading=True, split_sharp_edges=True)
    prop = actor.GetProperty()
    if hasattr(prop, "SetCoatStrength"):
        prop.SetCoatStrength(1.0)
        prop.SetCoatRoughness(0.02)


def build(scene, env, off_screen):
    pl = pv.Plotter(off_screen=off_screen, window_size=IMAGE_SIZE,
                    lighting="none")         # no lamps: only the diffuse dome lights the scene
    try:
        pl.set_environment_texture(env, is_srgb=False, show_background=False)
    except TypeError:
        pl.set_environment_texture(env, is_srgb=False)
    pl.set_background(BACKGROUND)
    legend = []

    if scene["wall"] is not None:
        glass(pl, scene["wall"], WALL_COLOR, WALL_OPACITY)
        if WALL_EDGES:
            pl.add_mesh(scene["edges"], color="#6B6B6B", line_width=1.2)
        legend.append(["wall (glass)", "#6B6B6B"])
    for (field, level, color, opacity, label_color), body in zip(FLUID_PHASES, scene["fluid"]):
        if body is not None:
            glass(pl, body, color, opacity)
            if scene["interface"]:
                legend.append(["%s surface (%s = %g)" % (field.split(".")[-1], field, level), label_color])
            else:
                legend.append(["%s (%s >= %g)" % (field.split(".")[-1], field, level), label_color])

    spheres = scene["spheres"]
    kw = dict(pbr=True, metallic=0.0, roughness=PARTICLE_ROUGHNESS, smooth_shading=True)
    if COLOR_BY_SPEED and "speed" in spheres.point_data:
        actor = pl.add_mesh(spheres, scalars="speed", cmap=PARTICLE_CMAP, clim=scene["clim"],
                            scalar_bar_args=dict(title="particle speed (m/s)", vertical=True,
                                                 position_x=0.86, position_y=0.3, width=0.06,
                                                 height=0.4, fmt="%.3f", color="black",
                                                 title_font_size=22, label_font_size=18),
                            **kw)
        legend.append(["particles (d = %s)" % scene["dlabel"], "#3b528b"])
    else:
        actor = pl.add_mesh(spheres, color=PARTICLE_COLOR, **kw)
        legend.append(["particles (d = %s)" % scene["dlabel"], PARTICLE_COLOR])
    prop = actor.GetProperty()
    if hasattr(prop, "SetCoatStrength"):
        prop.SetCoatStrength(1.0)
        prop.SetCoatRoughness(0.05)

    pl.add_legend(legend, bcolor=BACKGROUND, border=False, loc="upper left",
                  size=(0.42, 0.04 * len(legend)), face="rectangle", background_opacity=0.0)
    if scene["title"]:
        pl.add_text(scene["title"], position="lower_left", font_size=12, color="#333333")

    pl.enable_depth_peeling(number_of_peels=8)
    pl.enable_anti_aliasing("fxaa")            

    el, az = np.radians(ELEVATION), np.radians(AZIMUTH)
    pl.camera.focal_point = (0.0, 0.0, 0.0)
    pl.camera.position = tuple(3.0 * np.array([np.cos(el) * np.sin(az), np.sin(el),
                                               np.cos(el) * np.cos(az)]))
    pl.camera.up = (0.0, 1.0, 0.0)
    pl.reset_camera()
    pl.camera.zoom(1.1)
    return pl


def make_scene(args):
    particles = read_any(args.particles)
    if DIAMETER_FIELD not in particles.point_data:
        sys.exit("No '%s' in %s (fields: %s)" % (DIAMETER_FIELD, args.particles,
                                                list(particles.point_data.keys())))
    particles = particles.copy()
    if VELOCITY_FIELD in particles.point_data:
        particles.point_data["speed"] = np.linalg.norm(
            np.asarray(particles.point_data[VELOCITY_FIELD]), axis=1)
    d = np.asarray(particles.point_data[DIAMETER_FIELD])
    dlabel = ("%.3g mm" % (d[0] * 1e3)) if np.ptp(d) == 0 else ("%.3g-%.3g mm" % (d.min() * 1e3, d.max() * 1e3))
    clim = None
    if "speed" in particles.point_data:
        s = np.asarray(particles.point_data["speed"])
        clim = (float(s.min()), float(s.max())) if np.ptp(s) > 0 else (float(s.min()) * 0.9, float(s.max()) * 1.1 + 1e-12)

    wall = edges = None
    fluid = [None] * len(FLUID_PHASES)
    if args.surface:
        wall = outer_surface(read_any(args.surface))
        if WALL_EDGES:
            edges = wall.extract_feature_edges(feature_angle=30, boundary_edges=True,
                                               manifold_edges=False, non_manifold_edges=False)
    mismatch = False
    interface_only = INTERFACE_ONLY and not getattr(args, "closed", False)
    wanted =[p.strip() for p in args.phases.split(",")] if getattr(args, "phases", None) else None
    if args.fluid:
        grid = read_any(args.fluid, want_volume=True)
        lo, hi = np.asarray(grid.bounds).reshape(3, 2).T
        tol = 0.02 * (hi - lo).max()
        pts = np.asarray(particles.points)
        inside = np.all((pts >= lo - tol) & (pts <= hi + tol), axis=1)
        if inside.mean() < 0.5:
            mismatch = True
            print("WARNING: %d of %d particles lie outside the fluid domain "
                  "(x %.3g..%.3g, y %.3g..%.3g, z %.3g..%.3g). Are both files from the same "
                  "case and time step?" % ((~inside).sum(), len(pts), lo[0], hi[0], lo[1], hi[1], lo[2], hi[2]))
        names = [p[0] for p in FLUID_PHASES]
        if any(n not in grid.point_data and n in grid.cell_data for n in names):
            grid = grid.copy()
            grid.clear_point_data()
            grid = grid.cell_data_to_point_data()    # cell values only: interpolate to points
        for i, (field, level, *_rest) in enumerate(FLUID_PHASES):
            if wanted is not None and field not in wanted:
                continue
            if field not in grid.point_data:
                print("No field %s in %s; it is not drawn." % (field, args.fluid))
                continue
            g = grid.copy()
            g.set_active_scalars(field, preference="point")
            if interface_only:      # isosurface: the phase surface itself, no domain boundary
                surf = g.contour(isosurfaces=[level], scalars=field)
                if surf.n_cells:
                    fluid[i] = surf.triangulate().clean()
            else:                   # closed body: region >= level, boundary faces included
                region = g.clip_scalar(scalars=field, value=level, invert=False)
                if region.n_cells:
                    fluid[i] = outer_surface(region)

    sphere = pv.Sphere(radius=0.5, theta_resolution=40, phi_resolution=40)  # unit diameter
    spheres = particles.glyph(geom=sphere, scale=DIAMETER_FIELD, factor=1.0, orient=False)

    # one transform for all parts: centre on everything drawn, unit size, UP_AXIS up
    parts = [m for m in [spheres, wall] + fluid if m is not None]
    b = np.array([np.asarray(m.bounds).reshape(3, 2) for m in parts])
    lo, hi = b[:, :, 0].min(axis=0), b[:, :, 1].max(axis=0)
    center = (lo + hi) / 2
    scale = 1.0 / max(hi - lo)

    def tf(mesh):
        return None if mesh is None else to_screen_up(mesh.translate(-center).scale(scale))

    times = []
    tp, ts = file_time(args.particles), (file_time(args.surface) if args.surface else None)
    if tp is not None:
        times.append("particles t = %g s" % tp)
    if ts is not None and ts != tp:
        times.append("wall t = %g s" % ts)
        print("Note: the wall file is from t = %g s, the particles from t = %g s." % (ts, tp))
    if mismatch:
        times.append("WARNING: particles lie outside the fluid domain (different case or time?)")
    return dict(spheres=tf(spheres), wall=tf(wall), edges=tf(edges), fluid=[tf(b) for b in fluid],
                clim=clim, dlabel=dlabel, title="   ".join(times), interface=interface_only)


def main():
    ap = argparse.ArgumentParser(description="Render phasicFlow particles, walls and air.")
    ap.add_argument("particles", help="particles file from pFlowToVTK (.vtk/.vtm)")
    ap.add_argument("--surface", help="wall geometry file from pFlowToVTK")
    ap.add_argument("--fluid", help="OpenFOAM output, e.g. internal.vtu (same case and time)")
    ap.add_argument("--phases", help="fluid phases to draw, comma-separated "
                                     "(default: all of %s)" % ",".join(p[0] for p in FLUID_PHASES))
    ap.add_argument("--closed", action="store_true",
                    help="draw closed phase bodies (with domain-boundary faces) instead of only the phase surface")
    ap.add_argument("-o", "--out", help="PNG to write (default: <particles file>_render.png)")
    ap.add_argument("--no-window", action="store_true", help="only save the PNG")
    args = ap.parse_args()

    out = args.out or os.path.splitext(args.particles)[0] + "_render.png"
    scene = make_scene(args)
    env = studio_environment()
    pl = build(scene, env, off_screen=True)
    pl.screenshot(out)
    pl.close()
    print("saved", os.path.abspath(out))
    if not args.no_window:
        build(scene, env, off_screen=False).show()


if __name__ == "__main__":
    main()
