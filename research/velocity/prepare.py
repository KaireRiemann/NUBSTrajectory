"""Build a private test copy. Leave library visibility and solver behavior unchanged."""
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parents[1]
out=here/'build'
out.mkdir(exist_ok=True)
for f in ['NUBSTrajectory.hpp','nubs/polynomial_cache.hpp']:
    p=out/f
    p.parent.mkdir(exist_ok=True)
    p.write_text((root/'include'/f).read_text().replace('protected:', 'public:').replace('private:', 'public:'))
src=(root/'src/bench_complete_gradient.cpp').read_text()
# Reuse the exact objective, input generation, and median timer from the project.
(out/'objective.hpp').write_text('#include "complete_objective.hpp"\nnamespace {\n' + src[src.index('template <typename F>\ndouble medianTime'):src.index('template <int S, bool Uniform>\nvoid measure')]+'\n}\n')
