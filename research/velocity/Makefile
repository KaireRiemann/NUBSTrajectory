CXXFLAGS = -std=c++17 -O3 -DNDEBUG -Ibuild -I../../src -I../../include -I/usr/include/eigen3
all: build/check build/accuracy build/quick build/timing
build/objective.hpp: prepare.py ../../src/complete_objective.hpp ../../src/bench_complete_gradient.cpp ../../include/NUBSTrajectory.hpp ../../include/nubs/polynomial_cache.hpp
	python3 prepare.py
build/%: %.cpp interface.hpp fused.hpp build/objective.hpp reference.hpp
	$(CXX) $(CXXFLAGS) $< -o $@
build/precision: accuracy.cpp interface.hpp fused.hpp build/objective.hpp reference.hpp
	$(CXX) $(CXXFLAGS) -DDIGITS=150 $< -o $@
run: all
	mkdir -p results
	build/check > results/check.csv
	build/quick > results/quick.csv
	build/accuracy 58 > results/accuracy.csv
	taskset -c 0 build/timing 100 > results/timing.csv
	taskset -c 0 build/timing 30 focus > results/focus.csv
	python3 summary.py

verify: build/precision
	build/precision 58 > build/ref150.csv
	python3 verify.py

sanitize: build/objective.hpp
	$(CXX) $(CXXFLAGS) -O1 -g0 -fsanitize=address,undefined -fno-omit-frame-pointer quick.cpp -o build/quick_sanitized
	build/quick_sanitized > build/quick-sanitized.csv

COMPACT_FLAGS = $(filter-out -Ibuild,$(CXXFLAGS))
build/compact_test build/compact_bench: build/%: %.cpp ../../include/nubs/compact.hpp ../../include/nubs/pva_grid.hpp ../../src/complete_objective.hpp
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) $< -o $@
build/compact_accuracy: accuracy.cpp reference.hpp ../../include/nubs/compact.hpp ../../include/nubs/pva_grid.hpp ../../src/complete_objective.hpp
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) -DCOMPACT_REFERENCE $< -o $@

build/compact_native: compact_bench.cpp ../../include/nubs/compact.hpp ../../include/nubs/pva_grid.hpp ../../src/complete_objective.hpp
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) -march=native $< -o $@

results/accuracy.csv: build/accuracy
	mkdir -p results
	build/accuracy 58 > $@.tmp && mv $@.tmp $@

.PHONY: compact compact-sanitize
compact: results/accuracy.csv build/compact_bench build/compact_test build/compact_accuracy build/compact_native
	mkdir -p results
	build/compact_test
	build/compact_accuracy 58 > results/compact_accuracy.csv
	for run in 1 2 3; do taskset -c 0 build/compact_bench 64 > results/compact_$$run.csv || exit 1; done
	taskset -c 0 build/compact_native 64 > results/compact_native.csv
	python3 compact_summary.py

compact-sanitize:
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) -O1 -g0 -fsanitize=address,undefined -fno-omit-frame-pointer compact_test.cpp -o build/compact_sanitized
	build/compact_sanitized

BLOCK_HEADERS = block_thomas.hpp ../../include/nubs/compact.hpp ../../include/nubs/pva_grid.hpp ../../src/complete_objective.hpp
build/block_test build/block_bench: build/%: %.cpp $(BLOCK_HEADERS)
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) $< -o $@
build/block_accuracy: accuracy.cpp reference.hpp $(BLOCK_HEADERS)
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) -DCOMPACT_REFERENCE -DBLOCK_REFERENCE $< -o $@

# Optional cross-check against a local SplineTrajectory.hpp checkout.
build/block_spline: block_test.cpp $(BLOCK_HEADERS) $(SPLINE_INCLUDE)/SplineTrajectory.hpp
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) -DCHECK_SPLINE -I$(SPLINE_INCLUDE) $< -o $@

build/block_native: block_bench.cpp $(BLOCK_HEADERS)
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) -march=native $< -o $@

.PHONY: block block-sanitize
block: build/block_test build/block_accuracy build/block_bench build/block_native
	mkdir -p results
	build/block_test > results/block_test.csv
	build/block_accuracy 58 > results/block_accuracy.csv
	for run in 1 2 3; do taskset -c 0 build/block_bench 48 > results/block_$$run.csv || exit 1; done
	taskset -c 0 build/block_native 48 > results/block_native.csv
	python3 block_summary.py

block-sanitize:
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) -O1 -g0 -fsanitize=address,undefined -fno-omit-frame-pointer block_test.cpp -o build/block_sanitized
	build/block_sanitized

DIRECT_HEADERS = $(BLOCK_HEADERS) direct_driver.hpp ../../include/nubs/direct.hpp
build/direct_test build/direct_bench build/direct_accuracy: build/%: %.cpp $(DIRECT_HEADERS)
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) $< -o $@
build/direct_native: direct_bench.cpp $(DIRECT_HEADERS)
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) -march=native $< -o $@
build/accuracy build/precision build/compact_accuracy build/block_accuracy build/direct_accuracy: reference_cases.hpp reference.hpp

.PHONY: direct direct-sanitize
direct: build/direct_test build/direct_accuracy build/direct_bench build/direct_native
	mkdir -p results
	build/direct_test > results/direct_test.csv
	build/direct_accuracy > results/direct_accuracy.csv
	for run in 1 2 3; do taskset -c 0 build/direct_bench 24 > results/direct_$$run.csv || exit 1; done
	taskset -c 0 build/direct_native 24 > results/direct_native.csv
	python3 direct_summary.py

direct-sanitize:
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) -O1 -g0 -fsanitize=address,undefined -fno-omit-frame-pointer direct_test.cpp -o build/direct_sanitized
	build/direct_sanitized

build/comparison/legacy/NUBSTrajectory.hpp: prepare_full_lu.py
	python3 prepare_full_lu.py

build/compare_full_lu: compare_full_lu.cpp block_thomas.hpp build/comparison/legacy/NUBSTrajectory.hpp ../../include/nubs/compact.hpp ../../include/nubs/polynomial_cache.hpp ../../include/gcopter/minco.hpp
	$(CXX) $(COMPACT_FLAGS) -Ibuild/comparison $< -o $@

.PHONY: full-lu full-lu-data
BENCH_CPU ?= 0
full-lu-data: build/compare_full_lu
	mkdir -p results/full_lu
	for run in 1 2 3; do taskset -c $(BENCH_CPU) build/compare_full_lu 12000 > results/full_lu/batch_$$run.csv || exit 1; done

full-lu: full-lu-data
	python3 plot_full_lu.py
