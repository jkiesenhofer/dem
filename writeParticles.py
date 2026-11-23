"""
Writes settings/particlesDict (phasicFlow) with one particle at an exact spot.

For the bubble terminal-velocity check the particle is parked at rest on the
floor, 4.5 bubble diameters below the bubble, inside the refined column, so it
does not disturb the rising bubble (assumes the particle is denser than water).

Placement: with method `ordered`, phasicFlow puts the first point at the lower
corner (min) of the region, so a small box whose min is the target position
places the single particle exactly there.
"""

# ---------------------------------------------------------------- parameters
PARTICLE_D = 0.0008      # diameter of shape sph1 [m] -> must match your shapes file
Z_FLOOR    = 0.010      # floor height [m] (= -BELOW_D * D_BUBBLE in writeMesh.py)
GAP        = 0.0001      # small gap so the particle does not start in contact

# Parked on the floor below the bubble, at rest (bubble-only run)
POSITION = (0.0, 0.0, 0.003)
VELOCITY = (0.0, 0.0, 0.0)

# Particle-bubble collision instead: start at rest on the axis, 10 d above the
# bubble, so the bubble is near terminal velocity when they meet (the meeting
# time depends on the particle's settling velocity):
# POSITION = (0.0, 0.0, 0.020)
# VELOCITY = (0.0, 0.0, 0.0)
# ---------------------------------------------------------------------------


def vec(p):
    return "(" + " ".join(f"{x:.6g}" for x in p) + ")"


box_min = POSITION
box_max = tuple(x + PARTICLE_D for x in POSITION)

content = r"""/* -------------------------------*- C++ -*--------------------------------- *\
|  phasicFlow File                                                            |
|  copyright: www.cemf.ir                                                     |
\* ------------------------------------------------------------------------- */

objectName 	particlesDict;
objectType 	dictionary;
fileFormat 	ASCII;

setFields
{
	defaultValue
	{
		velocity 		realx3 	""" + vec(VELOCITY) + r"""; 	// linear velocity (m/s)
		rVelocity 		realx3 	(0 0 0);  	// rotational velocity (rad/s)
		shapeName 		word	sph1; 		// name of the particle shape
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
        distance   """ + f"{PARTICLE_D:g}" + r""";          // spacing between particle centres

        numPoints  1;               // number of particles in the simulation

        axisOrder  (z x y);         // axis order for filling the space with particles
    }

    regionType box;                 // the single particle goes to boxInfo.min

    boxInfo
    {
        min """ + vec(box_min) + r""";

        max """ + vec(box_max) + r""";
    }
}


"""

with open("settings/particlesDict", "w") as f:
    f.write(content)

print(f"particlesDict: particle at {vec(POSITION)} m, velocity {vec(VELOCITY)} m/s")
