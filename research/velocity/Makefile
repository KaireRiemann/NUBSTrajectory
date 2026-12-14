CXXFLAGS = -std=c++17 -O3 -DNDEBUG -Ibuild -I../../tests/support -I../../include -I/usr/include/eigen3
PUBLIC_HEADERS = ../../include/NUBSTrajectory.hpp $(wildcard ../../include/nubs/*.hpp ../../include/nubs/*/*.hpp)
FIXTURES = ../../tests/support/complete_objective.hpp $(wildcard ../../tests/support/tools/*.hpp)
COMPACT_HEADERS = $(PUBLIC_HEADERS) $(FIXTURES)
DIRECT_HEADERS = $(COMPACT_HEADERS) ../../tests/support/direct_driver.hpp

# Reuse the same sources as CMake. Only research-specific experiments live here.
all: build/check build/accuracy build/quick build/timing
build/NUBSTrajectory.hpp: prepare.py $(PUBLIC_HEADERS)
	python3 prepare.py
build/%: %.cpp interface.hpp fused.hpp build/NUBSTrajectory.hpp $(FIXTURES) reference.hpp
	$(CXX) $(CXXFLAGS) $< -o $@
build/timing: ../../tests/support/median_time.hpp
build/precision: accuracy.cpp interface.hpp fused.hpp build/NUBSTrajectory.hpp $(FIXTURES) reference.hpp
	$(CXX) $(CXXFLAGS) -DDIGITS=150 $< -o $@
run: all
	mkdir -p results
	build/check > results/check.csv
	build/quick > results/quick.csv
	build/accuracy 58 > results/accuracy.csv
	taskset -c $(BENCH_CPU) build/timing 100 > results/timing.csv
	taskset -c $(BENCH_CPU) build/timing 30 focus > results/focus.csv
	python3 summary.py

verify: build/precision
	build/precision 58 > build/ref150.csv
	python3 verify.py

sanitize: build/NUBSTrajectory.hpp
	$(CXX) $(CXXFLAGS) -O1 -g0 -fsanitize=address,undefined -fno-omit-frame-pointer quick.cpp -o build/quick_sanitized
	build/quick_sanitized > build/quick-sanitized.csv

COMPACT_FLAGS = $(filter-out -Ibuild,$(CXXFLAGS))
build/compact_test: ../../tests/test_compact.cpp
build/compact_bench: ../../benchmarks/bench_compact.cpp
build/block_test: ../../tests/test_block_thomas.cpp
build/block_bench: ../../benchmarks/bench_block_thomas.cpp
build/direct_test: ../../tests/test_direct.cpp $(DIRECT_HEADERS)
build/direct_bench: ../../benchmarks/bench_direct.cpp $(DIRECT_HEADERS)
build/direct_accuracy: direct_accuracy.cpp $(DIRECT_HEADERS)
build/compact_test build/compact_bench build/block_test build/block_bench build/direct_test build/direct_bench build/direct_accuracy: $(COMPACT_HEADERS)
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) $(filter %.cpp,$^) -o $@
build/compact_accuracy: accuracy.cpp reference.hpp $(COMPACT_HEADERS)
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) -DCOMPACT_REFERENCE $< -o $@

build/compact_native: ../../benchmarks/bench_compact.cpp $(COMPACT_HEADERS)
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
	for run in 1 2 3; do taskset -c $(BENCH_CPU) build/compact_bench 64 > results/compact_$$run.csv || exit 1; done
	taskset -c $(BENCH_CPU) build/compact_native 64 > results/compact_native.csv
	python3 compact_summary.py

compact-sanitize:
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) -O1 -g0 -fsanitize=address,undefined -fno-omit-frame-pointer ../../tests/test_compact.cpp -o build/compact_sanitized
	build/compact_sanitized

build/block_accuracy: accuracy.cpp reference.hpp $(COMPACT_HEADERS)
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) -DCOMPACT_REFERENCE -DBLOCK_REFERENCE $< -o $@

# Optional cross-check against a local SplineTrajectory.hpp checkout.
build/block_spline: ../../tests/test_block_thomas.cpp $(COMPACT_HEADERS) $(SPLINE_INCLUDE)/SplineTrajectory.hpp
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) -DCHECK_SPLINE -I$(SPLINE_INCLUDE) $< -o $@

build/block_native: ../../benchmarks/bench_block_thomas.cpp $(COMPACT_HEADERS)
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) -march=native $< -o $@

.PHONY: block block-sanitize
block: build/block_test build/block_accuracy build/block_bench build/block_native
	mkdir -p results
	build/block_test > results/block_test.csv
	build/block_accuracy 58 > results/block_accuracy.csv
	for run in 1 2 3; do taskset -c $(BENCH_CPU) build/block_bench 48 > results/block_$$run.csv || exit 1; done
	taskset -c $(BENCH_CPU) build/block_native 48 > results/block_native.csv
	python3 block_summary.py

block-sanitize:
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) -O1 -g0 -fsanitize=address,undefined -fno-omit-frame-pointer ../../tests/test_block_thomas.cpp -o build/block_sanitized
	build/block_sanitized

build/direct_native: ../../benchmarks/bench_direct.cpp $(DIRECT_HEADERS)
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) -march=native $< -o $@
build/accuracy build/precision build/compact_accuracy build/block_accuracy build/direct_accuracy: reference_cases.hpp reference.hpp

.PHONY: direct direct-sanitize
direct: build/direct_test build/direct_accuracy build/direct_bench build/direct_native
	mkdir -p results
	build/direct_test > results/direct_test.csv
	build/direct_accuracy > results/direct_accuracy.csv
	for run in 1 2 3; do taskset -c $(BENCH_CPU) build/direct_bench 24 > results/direct_$$run.csv || exit 1; done
	taskset -c $(BENCH_CPU) build/direct_native 24 > results/direct_native.csv
	python3 direct_summary.py

direct-sanitize:
	mkdir -p build
	$(CXX) $(COMPACT_FLAGS) -O1 -g0 -fsanitize=address,undefined -fno-omit-frame-pointer ../../tests/test_direct.cpp -o build/direct_sanitized
	build/direct_sanitized

build/comparison/legacy/NUBSTrajectory.hpp: prepare_full_lu.py
	python3 prepare_full_lu.py

build/compare_full_lu: compare_full_lu.cpp $(PUBLIC_HEADERS) build/comparison/legacy/NUBSTrajectory.hpp ../../include/gcopter/minco.hpp
	$(CXX) $(COMPACT_FLAGS) -Ibuild/comparison $< -o $@

.PHONY: full-lu full-lu-data full-lu-plot
BENCH_CPU ?= 0
full-lu-data: build/compare_full_lu
	mkdir -p results/full_lu
	for run in 1 2 3; do taskset -c $(BENCH_CPU) build/compare_full_lu 12000 > results/full_lu/batch_$$run.csv || exit 1; done

full-lu: full-lu-data
	python3 plot_full_lu.py --docs-dir ../../docs --archive

full-lu-plot:
	python3 plot_full_lu.py --docs-dir ../../docs
