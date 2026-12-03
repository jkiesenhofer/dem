"""
Writes the DEM (phasicFlow) particle set-up from caseParams.py:

  settings/particlesDict   N_X x N_Y particles (all the same size, sph1), at rest,
                           in a flat square grid centred on GRID_CENTRE
  caseSetup/shapes         particle diameter (sph1)
  settings/settingsDict    DEM time step 'dt' from the particle's Rayleigh time

Fixes relative to the old script:
  * Z_FLOOR had the wrong sign (+0.010; the floor is at -0.010), and the
    particle was actually placed at z = +0.008, i.e. 4 bubble diameters ABOVE
    the bubble, on its axis - not parked on the floor as documented.
  * The DEM time step (1e-5 s) was ~2x the Rayleigh time of a 50 um particle,
    so any contact (floor, wall) would be unstable.
  * A 'collision' run is refused if the particle spans fewer than
    MIN_CELLS_PER_DP cells (resolved coupling cannot see it), unless
    ALLOW_UNRESOLVED_PARTICLE = True.

Placement (phasicFlow method `ordered`, see positionOrdered.cpp):
  the first particle goes exactly on boxInfo.min; the next ones are placed every
  `distance` along the 1st axis of axisOrder; when a point passes boxInfo.max on
  that axis the row restarts one `distance` further along the 2nd axis, and so on.
  The box below is sized so that every row holds exactly N_X particles and there
  are exactly N_Y rows. The 3rd axis gets 1.5 x SPACING of room only because
  phasicFlow steps once more after the last particle and stops with an error if
  that step leaves the box; no particle is ever placed there.
"""
import math
import re
import sys

import bubbleTheory as bt
from caseParams import (MODE, PARTICLE_D, PARTICLE_RHO, H, MIN_CELLS_PER_DP,
                        ALLOW_UNRESOLVED_PARTICLE, DEM_DT_FRACTION,
                        particle_position)

# ------------------------------------------------------------ particle layout
N_X, N_Y = 5, 4                 # particles along the 1st / 2nd in-plane axis (5 x 4 = 20)
                                # a perfect square needs N_X == N_Y (4 x 4 = 16, 5 x 5 = 25)
PLANE = ("x", "y")              # plane of the square; z is vertical here, so x-y = horizontal layer
SPACING = 1.5 * PARTICLE_D      # centre-to-centre distance; must be > PARTICLE_D (no initial overlap)
GRID_CENTRE = (0.0, 0.00041, 0.008)   # centre of the square (the old single-particle position)
VELOCITY = (0.0, 0.0, 0.0)

N_PARTICLES = N_X * N_Y
AXES = ("x", "y", "z")


def vec(p, fmt=".6g"):
    return "(" + " ".join(f"{x:{fmt}}" for x in p) + ")"


def read_list(txt, key):
    m = re.search(key + r"\s*\(([^)]*)\)", txt)
    if not m:
        return []
    return m.group(1).split()


# ------------------------------------------------------------ resolution check
cells_across = PARTICLE_D / H
if MODE == "collision" and cells_across < MIN_CELLS_PER_DP and not ALLOW_UNRESOLVED_PARTICLE:
    sys.exit(
        f"\nERROR (writeParticles.py): particle d = {PARTICLE_D*1e6:g} um spans only "
        f"{cells_across:.2f} cells (h = {H*1e6:g} um).\n"
        f"  A resolved (immersed-boundary) coupling needs >= {MIN_CELLS_PER_DP} cells across "
        f"the particle, i.e. d >= {MIN_CELLS_PER_DP*H*1e3:.2f} mm on this mesh.\n"
        "  Increase PARTICLE_D or CELLS_PER_D in caseParams.py, or set\n"
        "  ALLOW_UNRESOLVED_PARTICLE = True if you really want to run it anyway.\n")

# ------------------------------------------------------------ grid -> phasicFlow box
if len(PLANE) != 2 or PLANE[0] == PLANE[1] or not set(PLANE) <= set(AXES):
    sys.exit(f"ERROR: PLANE must be two different axes out of x, y, z, got {PLANE}")
if N_X < 1 or N_Y < 1:
    sys.exit("ERROR: N_X and N_Y must be >= 1")
if SPACING <= PARTICLE_D:
    sys.exit(f"ERROR: SPACING = {SPACING:g} m must be larger than PARTICLE_D = {PARTICLE_D:g} m, "
             "otherwise neighbouring particles start overlapping")

axis_order = (PLANE[0], PLANE[1], next(a for a in AXES if a not in PLANE))
counts = {axis_order[0]: N_X, axis_order[1]: N_Y, axis_order[2]: 1}

box_min, box_max = [], []
for i, a in enumerate(AXES):
    n = counts[a]
    lo = GRID_CENTRE[i] - 0.5 * (n - 1) * SPACING          # centre of the first particle
    if a == axis_order[2]:
        hi = lo + 1.5 * SPACING                            # room for phasicFlow's final step
    else:
        hi = lo + (n - 1) * SPACING + 0.5 * SPACING        # n-th fits, (n+1)-th falls outside
    box_min.append(lo)
    box_max.append(hi)

# Expected centres (same stepping as phasicFlow), used only for the summary print.
positions = []
for j in range(N_Y):
    for i in range(N_X):
        p = list(box_min)
        p[AXES.index(axis_order[0])] += i * SPACING
        p[AXES.index(axis_order[1])] += j * SPACING
        positions.append(tuple(p))

# ------------------------------------------------------------ particlesDict
content = r"""/* -------------------------------*- C++ -*--------------------------------- *\
|  phasicFlow File                                                            |
|  copyright: www.cemf.ir                                                     |
\* ------------------------------------------------------------------------- */

objectName 	particlesDict;
objectType 	dictionary;
fileFormat 	ASCII;

// Generated by writeParticles.py from caseParams.py (MODE = """ + MODE + r""")
// """ + (f"{N_X} x {N_Y} = {N_PARTICLES} particles in the {PLANE[0]}-{PLANE[1]} plane, "
         f"centre {vec(GRID_CENTRE)}, spacing {SPACING:g} m") + r"""

setFields
{
	defaultValue
	{
		velocity 		realx3 	""" + vec(VELOCITY) + r"""; 	// linear velocity (m/s)
		rVelocity 		realx3 	(0 0 0);  	// rotational velocity (rad/s)
		shapeName 		word	sph1; 		// name of the particle shape (all particles)
	}

	selectors
	{}
}


positionParticles
{
    method ordered;

    mortonSorting No;

    orderedInfo
    {
        distance   """ + f"{SPACING:.10g}" + r""";          // spacing between particle centres

        numPoints  """ + f"{N_PARTICLES}" + r""";               // number of particles in the simulation

        axisOrder  (""" + " ".join(axis_order) + r""");         // fill rows along the 1st axis, then the 2nd
    }

    regionType box;                 // first particle goes to boxInfo.min

    boxInfo
    {
        min """ + vec(box_min, ".10g") + r""";

        max """ + vec(box_max, ".10g") + r""";
    }
}


"""
with open("settings/particlesDict", "w") as f:
    f.write(content)

# ------------------------------------------------------------ shapes
shapes = r"""/* -------------------------------*- C++ -*--------------------------------- *\
|  phasicFlow File                                                            |
|  copyright: www.cemf.ir                                                     |
\* ------------------------------------------------------------------------- */

objectName 	sphereDict;
objectType 	sphereShape;
fileFormat 	ASCII;

// Generated by writeParticles.py from caseParams.py

names 		(sph1); 	// names of shapes

diameters 	(""" + f"{PARTICLE_D:g}" + r""" );	// diameter of shapes

materials	(sphereMat );	// material names for shapes
"""
with open("caseSetup/shapes", "w") as f:
    f.write(shapes)

# ------------------------------------------------------------ DEM time step
with open("caseSetup/interaction") as f:
    inter = re.sub(r"//[^\n]*", "", f.read())
mats = read_list(inter, r"\bmaterials")
dens = [float(x) for x in read_list(inter, r"\bdensities")]
G = [float(x) for x in read_list(inter, r"\bGeff")]
nu = [float(x) for x in read_list(inter, r"\bnu")]
rho_p = dens[mats.index("sphereMat")] if "sphereMat" in mats else PARTICLE_RHO
if abs(rho_p - PARTICLE_RHO) > 1e-9:
    print(f"  WARNING: caseSetup/interaction density of sphereMat = {rho_p:g} "
          f"but caseParams.PARTICLE_RHO = {PARTICLE_RHO:g}; using {rho_p:g}")
t_r = bt.rayleigh_time(PARTICLE_D, rho_p, max(G), min(nu))
raw_dt = DEM_DT_FRACTION * t_r
exp = math.floor(math.log10(raw_dt))
dem_dt = math.floor(raw_dt / 10**(exp - 1)) * 10**(exp - 1)      # 2 significant digits, rounded down

with open("settings/settingsDict") as f:
    sd = f.read()
sd, n = re.subn(r"(?m)^(dt\s+)[^;]+;[^\n]*",
                rf"\g<1>{dem_dt:.3g};   // DEM step = {DEM_DT_FRACTION:g} x Rayleigh time "
                rf"({t_r:.3g} s), written by writeParticles.py", sd)
if n != 1:
    sys.exit("ERROR: could not find 'dt' in settings/settingsDict")
with open("settings/settingsDict", "w") as f:
    f.write(sd)

half_x = 0.5 * ((N_X - 1) * SPACING + PARTICLE_D)
half_y = 0.5 * ((N_Y - 1) * SPACING + PARTICLE_D)
print(f"particles ({MODE}): {N_PARTICLES} x d = {PARTICLE_D*1e6:g} um, {N_X} x {N_Y} grid in the "
      f"{PLANE[0]}-{PLANE[1]} plane centred at {vec(GRID_CENTRE)} m")
print(f"  spacing {SPACING*1e6:g} um (gap {(SPACING-PARTICLE_D)*1e6:g} um); outer edges at "
      f"{PLANE[0]} = centre +/- {half_x*1e6:g} um, {PLANE[1]} = centre +/- {half_y*1e6:g} um")
print(f"  first / last particle centre: {vec(positions[0])} / {vec(positions[-1])} m")
print(f"  {cells_across:.2f} cells across each particle")
print(f"  DEM dt = {dem_dt:.3g} s  (Rayleigh time {t_r:.3g} s)")
if cells_across < MIN_CELLS_PER_DP:
    print(f"  NOTE: particle is not resolved by the CFD mesh "
          f"(needs >= {MIN_CELLS_PER_DP} cells across) - fine for the bubbleOnly run.")
