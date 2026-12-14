"""Expose internal diagnostics only in a private copy for legacy experiments."""
from pathlib import Path

here = Path(__file__).resolve().parent
root = here.parents[1]
for header in ("NUBSTrajectory.hpp", "nubs/trajectory.hpp", "nubs/polynomial_cache.hpp"):
    target = here / "build" / header
    target.parent.mkdir(parents=True, exist_ok=True)
    source = (root / "include" / header).read_text()
    target.write_text(source.replace("protected:", "public:").replace("private:", "public:"))
