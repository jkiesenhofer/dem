"""
Writes system/controlDict for the rising-bubble case.

maxDeltaT is set from the capillary time-step limit (Brackbill et al. 1992),
which is what limits dt for a small bubble, not the Courant number.
"""
import math
from string import Template

# ---------------------------------------------------------------- parameters
D_BUBBLE       = 0.002    # bubble diameter [m]           (same as writeMesh.py)
CELLS_PER_D    = 16       # cells per bubble diameter     (same as writeMesh.py)
SIGMA          = 0.07     # surface tension [N/m]         (as in constant/transportProperties)
RHO_LIQ        = 1000.0   # liquid density [kg/m3]
RHO_GAS        = 1.0      # gas density [kg/m3]
GAS_PHASE      = "air"    # name of the gas phase -> field alpha.<GAS_PHASE>

END_TIME       = 0.08     # [s] ~50-100 ms to reach terminal velocity; at 0.08 s
                          #     the bubble is ~20 mm up, still clear of the top
WRITE_INTERVAL = 0.002    # [s] 40 field writes
WRITE_FORMAT   = "binary" # ~2.4M cells: ascii would need >10 GB for 40 writes
# ---------------------------------------------------------------------------

h = D_BUBBLE / CELLS_PER_D
dt_capillary = math.sqrt(0.5 * (RHO_LIQ + RHO_GAS) * h**3 / (2 * math.pi * SIGMA))
max_dt = float(f"{0.5 * dt_capillary:.2g}")      # 0.5 safety factor
start_dt = float(f"{0.1 * max_dt:.2g}")          # small first step, adjustTimeStep ramps up

content = Template(r"""/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      controlDict;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

application     resolvedSphereVoFPFPlus;

startFrom       startTime;

startTime       0;

stopAt          endTime;

endTime         $endTime;

deltaT          $deltaT;

writeControl    adjustable;

writeInterval   $writeInterval;

purgeWrite      0;

writeFormat     $writeFormat;

writePrecision  6;

writeCompression off;

timeFormat      general;

timePrecision   6;

runTimeModifiable yes;

adjustTimeStep  yes;

maxCo           0.5;

maxAlphaCo      0.5;

// capillary time-step limit for h = $h m: $dtCap s (x 0.5 safety)
maxDeltaT       $maxDeltaT;

functions
{
    // Rise velocity: U averaged over the gas phase
    // -> postProcessing/bubbleVelocity/0/volFieldValue.dat (z component)
    bubbleVelocity
    {
        type            volFieldValue;
        libs            (fieldFunctionObjects);
        fields          (U);
        operation       weightedVolAverage;
        weightField     alpha.$gas;
        regionType      all;
        writeFields     false;
        writeControl    timeStep;
        writeInterval   1;
        log             false;
    }

    // Gas volume: should stay close to the initial bubble volume
    bubbleVolume
    {
        type            volFieldValue;
        libs            (fieldFunctionObjects);
        fields          (alpha.$gas);
        operation       volIntegrate;
        regionType      all;
        writeFields     false;
        writeControl    timeStep;
        writeInterval   1;
        log             false;
    }
}

// ************************************************************************* //
""").substitute(
    endTime=f"{END_TIME:g}",
    deltaT=f"{start_dt:g}",
    writeInterval=f"{WRITE_INTERVAL:g}",
    writeFormat=WRITE_FORMAT,
    maxDeltaT=f"{max_dt:g}",
    h=f"{h:.4g}",
    dtCap=f"{dt_capillary:.3g}",
    gas=GAS_PHASE,
)

with open("system/controlDict", "w") as f:
    f.write(content)

print(f"controlDict: endTime {END_TIME:g} s, maxDeltaT {max_dt:g} s "
      f"(capillary limit {dt_capillary:.3g} s), >= {END_TIME/max_dt:.0f} time steps")
