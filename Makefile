# Use system g++ cleanly (avoids broken conda cross-compiler env vars like CXX/LDFLAGS)
CXX = g++
ARCH_FLAGS = -march=x86-64 -mpopcnt
OPT_FLAGS = -O3 -std=c++17 $(ARCH_FLAGS) -Wall -Wextra -Wno-unused-parameter -pthread
LIBS = -pthread -lz

SRCS = src/main.cpp src/ref_index.cpp src/aligner.cpp src/fast_gzip.cpp src/sam_bam.cpp src/pairing_prune.cpp src/ilp_solver.cpp src/pdf_plot.cpp
OBJS = $(SRCS:.cpp=.o)

.PHONY: all clean index setup-data test

all: fast_optitype build_index

src/%.o: src/%.cpp src/*.hpp
	$(CXX) $(OPT_FLAGS) -c $< -o $@

fast_optitype: $(OBJS)
	$(CXX) $(OPT_FLAGS) $(OBJS) -o fast_optitype $(LIBS)

build_index: src/build_index.cpp src/ref_index.o
	$(CXX) $(OPT_FLAGS) src/build_index.cpp src/ref_index.o -o build_index $(LIBS)

setup-data: build_index
	python3 scripts/setup_reference.py --data-dir data

index: build_index
	./build_index data

test: fast_optitype
	python3 tests/run_property_tests.py

clean:
	rm -f fast_optitype build_index src/*.o
