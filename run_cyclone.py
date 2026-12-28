"""Convert the inspected v2606 cyclone in place and run simpleFoam via WSL."""

import hashlib
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile


CASE = Path(r"C:\work\openfoam\v2606\cyclone")
ORIGINAL = "7825633d491d5a15408b7b24df37b7066c1453df5aaf865f31aa98ccd798d009"
LIMITS = {"p": 1e-4, "Ux": 1e-5, "Uy": 1e-5, "Uz": 1e-5, "k": 1e-5, "omega": 1e-5}

ENVIRONMENT = r"""
if [ -r /usr/lib/openfoam/openfoam2606/etc/bashrc ]; then
    source /usr/lib/openfoam/openfoam2606/etc/bashrc
elif [ -r /opt/openfoam2606/etc/bashrc ]; then
    source /opt/openfoam2606/etc/bashrc
fi
set -e
case "$WM_PROJECT_VERSION" in
    v2606|2606) ;;
    *) echo "OpenFOAM v2606 is required." >&2; exit 1 ;;
esac
for tool in blockMesh snappyHexMesh checkMesh simpleFoam; do
    command -v "$tool" || exit 1
done
geometry="$FOAM_TUTORIALS/resources/geometry/cyclone.stl.gz"
test -s "$geometry" || { echo "Missing $geometry" >&2; exit 1; }
gzip -t "$geometry"
"""

ALLRUN = "#!/bin/bash\ncd \"$(dirname \"$0\")\" || exit 1\n" + ENVIRONMENT + r"""
if [ -e constant/polyMesh ] || [ -e log.blockMesh ]; then
    echo "Existing mesh or logs found. Refusing to overwrite." >&2
    exit 1
fi
mkdir -p constant/triSurface
cp "$geometry" constant/triSurface/
run() {
    echo "Running $* (log.$1)"
    "$@" > "log.$1" 2>&1 || { tail -n 30 "log.$1"; exit 1; }
}
run blockMesh
run snappyHexMesh -overwrite
run checkMesh
grep -q 'Mesh OK\.' log.checkMesh || { tail -n 30 log.checkMesh; exit 1; }
awk '$1=="cells:" {n=$2} END {print n,"cells"; exit !(n>0 && n<=2000000)}' log.checkMesh
awk '
    $1=="inlet" || $1=="outlet" || $1=="walls" {patch=$1}
    $1=="nFaces" {if ($2+0>0) faces[patch]=1; patch=""}
    END {exit !(faces["inlet"] && faces["outlet"] && faces["walls"])}
' constant/polyMesh/boundary || { echo "Missing or empty patch"; exit 1; }
run simpleFoam
tail -n 15 log.simpleFoam
"""


def verify_source(case):
    digest = hashlib.sha256()
    for path in sorted(case.rglob("*"), key=lambda p: p.relative_to(case).as_posix()):
        name = path.relative_to(case).as_posix()
        if path.is_symlink() or (hasattr(path, "is_junction") and path.is_junction()):
            raise ValueError(f"Unexpected link at {path}")
        if path.is_file():
            digest.update(name.encode() + b"\0" + path.read_bytes() + b"\0")
        elif name not in {"0.orig", "constant", "system"}:
            raise ValueError(f"Unexpected directory at {path}")
    if digest.hexdigest() != ORIGINAL:
        raise ValueError("The case differs from the inspected MPPICFoam case. No conversion.")


def prepare(case, dest):
    def write(name, content):
        path = dest / name
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("x", encoding="ascii", newline="\n") as stream:
            stream.write(content)

    def dictionary(name, body):
        original = name + (".air" if name.endswith("turbulenceProperties") else "")
        text = (case / original).read_text(encoding="ascii")
        header = text[:text.index("}") + 1].replace("turbulenceProperties.air;", "turbulenceProperties;")
        write(name, header + "\n\n" + body.strip() + "\n")

    (dest / "system").mkdir()
    for name in ("blockMeshDict", "snappyHexMeshDict"):
        shutil.copyfile(case / "system" / name, dest / "system" / name)
    for field in ("U", "p", "k", "nut"):
        name = field if field == "p" else field + ".air"
        text = (case / "0.orig" / name).read_text(encoding="ascii")
        text = re.sub(r"(?m)^ +phi +phi\.air;\n", "", text).replace(".air;", ";")
        text = text.replace("fixedFluxPressure;\n        value $internalField;", "zeroGradient;")
        if field == "U":
            text = re.sub(r"(?m)^ +inletValue +uniform \(0 0 0\);\n", "", text)
        write("0/" + field, text)
        if field == "k":
            # k = 1 m2/s2, assumed L = 0.02 m, Cmu = 0.09.
            omega = 1.0 / (0.09**0.25 * 0.02)
            text = text.replace("object      k;", "object      omega;")
            text = text.replace("[0 2 -2", "[0 0 -1").replace("kqRWallFunction", "omegaWallFunction")
            text = text.replace("uniform 1;", f"uniform {omega:.9g}; // L = 0.02 m")
            write("0/omega", text)

    dictionary("constant/transportProperties", """
transportModel  Newtonian;
nu              [0 2 -1 0 0 0 0] 1.568e-05;
""")
    dictionary("constant/turbulenceProperties", """
simulationType  RAS;
RAS
{
    RASModel    kOmegaSST;
    turbulence  on;
    printCoeffs on;
}
""")
    dictionary("system/fvSchemes", """
ddtSchemes           { default steadyState; }
gradSchemes
{
    default           Gauss linear;
    grad(U)           cellLimited Gauss linear 1;
}
divSchemes
{
    default                           none;
    div(phi,U)                        bounded Gauss linearUpwind grad(U);
    div(phi,k)                        bounded Gauss upwind;
    div(phi,omega)                    bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U)))))     Gauss linear;
}
laplacianSchemes     { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes        { default corrected; }
wallDist             { method meshWave; }
""")
    dictionary("system/fvSolution", """
solvers
{
    p
    {
        solver          GAMG;
        tolerance       1e-8;
        relTol          0.01;
        smoother        GaussSeidel;
    }
    "(U|k|omega)"
    {
        solver          smoothSolver;
        smoother        symGaussSeidel;
        tolerance       1e-8;
        relTol          0.1;
    }
}
SIMPLE
{
    nNonOrthogonalCorrectors 1;
    residualControl
    {
        p             1e-4;
        U             1e-5;
        k             1e-5;
        omega         1e-5;
    }
}
relaxationFactors
{
    fields            { p 0.25; }
    equations         { U 0.6; k 0.6; omega 0.6; }
}
""")
    monitors = ""
    for label, patch, operation, field in (
        ("Qin", "inlet", "sum", "phi"),
        ("Qout", "outlet", "sum", "phi"),
        ("Pin", "inlet", "areaAverage", "p"),
    ):
        monitors += f"""
    {label}
    {{
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        writeControl    timeStep;
        writeInterval   1;
        writePrecision  12;
        log             false;
        writeFields     false;
        regionType      patch;
        name            {patch};
        operation       {operation};
        fields          ({field});
    }}
"""
    dictionary("system/controlDict", """
application     simpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         3000;
deltaT          1;
writeControl    timeStep;
writeInterval   250;
purgeWrite      2;
writeFormat     binary;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   8;
runTimeModifiable true;

functions
{
""" + monitors + """
    yPlus
    {
        type            yPlus;
        libs            (fieldFunctionObjects);
        writeControl    writeTime;
    }
}
""")
    write("cyclone.foam", "")
    write("Allrun", ALLRUN)


def find_wsl(case):
    result = subprocess.run(["wsl.exe", "--list", "--quiet"], stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT)
    output = result.stdout.decode("utf-16-le" if b"\0" in result.stdout else "utf-8", "replace")
    if result.returncode:
        raise RuntimeError(output.strip())
    for distro in output.splitlines():
        if not distro.strip() or distro.startswith("docker-"):
            continue
        command = ["wsl.exe", "-d", distro.strip(), "--cd", str(case), "--exec", "bash"]
        print(f"Checking {distro} ...", flush=True)
        check = ENVIRONMENT + "\ntest -f 0.orig/U.air && test -f system/controlDict\n"
        if subprocess.run(command + ["-s"], input=check.encode()).returncode == 0:
            return command
    raise RuntimeError("No WSL environment with v2606, its tutorial geometry and the case was found.")


def install(case):
    backup = case.with_name("cyclone.MPPICFoam.orig")
    if backup.exists():
        raise FileExistsError(f"Backup already exists at {backup}")
    with tempfile.TemporaryDirectory(dir=case.parent, prefix="cyclone-stage-") as root:
        stage = Path(root) / "cyclone"
        stage.mkdir()
        prepare(case, stage)
        verify_source(case)
        case.rename(backup)
        try:
            stage.rename(case)
        except OSError:
            backup.rename(case)
            raise
    print(f"Original saved at {backup}\nRunning in {case}", flush=True)


def report(case):
    log = (case / "log.simpleFoam").read_text(errors="replace")
    steps = re.split(r"(?m)^Time = +(\d+)\s*$", log)
    if len(steps) < 3 or not re.search(r"(?m)^End\s*$", log):
        raise ValueError("No completed solver run.")
    iteration = int(steps[-2])
    residuals = {}
    for field, value in re.findall(r"Solving for (\w+), Initial residual = ([^,]+),", steps[-1]):
        residuals.setdefault(field, float(value))  # First p solve, before non-orthogonal correction
    if not all((case / str(iteration) / name).is_file() for name in ("U", "p", "k", "omega", "nut")):
        raise ValueError(f"Missing fields at iteration {iteration}.")

    def read_monitor(name):
        directory = case / "postProcessing" / name / "0"
        file, = directory.glob("*.dat")
        rows = [line.split() for line in file.read_text().splitlines()
                if line.strip() and not line.lstrip().startswith("#")]
        if not rows or float(rows[-1][0]) != iteration:
            raise ValueError(f"{name} missing at iteration {iteration}")
        values = [float(row[1]) for row in rows[-50:]]
        if not all(map(math.isfinite, values)):
            raise ValueError(f"Invalid monitor values in {file}")
        return values

    qi, qo = read_monitor("Qin")[-1], read_monitor("Qout")[-1]
    dp = [1.2 * p for p in read_monitor("Pin")]  # Outlet p = 0, air density = 1.2 kg/m3
    imbalance = abs(qi + qo) / abs(qi) if qi else math.inf
    passed = (qi < 0 < qo and imbalance <= 0.001
              and all(0 <= residuals.get(field, math.inf) < limit for field, limit in LIMITS.items()))
    summary = (
        f"Iteration {iteration}, initial residuals {residuals}\n"
        f"Signed inlet {qi:.8g} m3/s, outlet {qo:.8g} m3/s, imbalance {imbalance:.5%}\n"
        f"Area-average static pressure difference (inlet - outlet) {dp[-1]:.8g} Pa\n"
        f"Range over last {len(dp)} iterations [{min(dp):.8g}, {max(dp):.8g}] Pa\n"
        f"Residual and flow balance checks {'PASS' if passed else 'FAIL'}\n"
    )
    print(summary)
    (case / "summary.txt").write_text(summary, encoding="ascii")
    return passed


def main():
    verify_source(CASE)
    command = find_wsl(CASE)
    install(CASE)
    subprocess.run(command + ["Allrun"], check=True)
    return 0 if report(CASE) else 2


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        print(f"Stopped. {error}", file=sys.stderr)
        sys.exit(1)
