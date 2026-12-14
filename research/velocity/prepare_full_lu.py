"""Compile the historical uncondensed NUBS alongside today's solver."""
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[2]
DEST = Path(__file__).resolve().parent / "build" / "comparison" / "legacy"
REV = "7526d80fb0d4fdc25fc5052757b8943637e95397"

for name in ("NUBSTrajectory.hpp", "nubs/banded_system.hpp", "nubs/basis.hpp",
             "nubs/dual.hpp", "nubs/timing_stencil.hpp"):
    source = subprocess.check_output(["git", "show", f"{REV}:include/{name}"], cwd=ROOT, text=True)
    # Only rename symbols/guards, and expose the original optimized analytic
    # control-to-waypoint/time pullback. No factorization code is replaced.
    source = re.sub(r'\bNUBS_([A-Z0-9_]+_HPP)\b', r'LEGACY_NUBS_\1', source)
    source = source.replace("namespace nubs", "namespace legacy_nubs").replace("nubs::", "legacy_nubs::")
    if name.startswith("nubs/"):
        source = source.replace('#include "nubs/', '#include "')
    if name == "NUBSTrajectory.hpp":
        marker = "    inline void propagateEnergyGradDerivativeControl("
        if source.count(marker) != 1 or "this->A.factorizeLU();" not in source:
            raise RuntimeError("Unexpected full LU baseline")
        source = source.replace(marker, "public:\n" + marker)
    output = DEST / name
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(source)
