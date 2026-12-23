# Tests of the spline basis functions and of their integration in the library.
#
#   make                 build all the tests (executables go in build/)
#   make test_shg        build a single test (same name as the source file)
#   make check           build and run the correctness tests
#   make clean           remove build/
#
# Run the tests from this folder, e.g. ./build/test_shg
# test_mass_quadgrid and test_mass_quadgrid_linear read mass.json from the
# current folder.

ROOT = ../..
DEPS = $(ROOT)/tutorial
LINEAR = $(ROOT)/MPM_linear/quadgrid_linear

CXX ?= g++
CXXFLAGS ?= -std=c++17 -O3
JSONINC = -I$(DEPS)/json/single_include/nlohmann -I$(DEPS)/json/single_include
TIMERINC = -I$(DEPS)/cdf_timer/src
TIMERSRC = $(DEPS)/cdf_timer/src/timer.cpp

# Spline library
LIBSRC = $(ROOT)/src/particles.cpp
LIBDEPS = $(LIBSRC) $(wildcard $(ROOT)/include/*.h)

# Library before the splines, used only by test_mass_quadgrid_linear
LINEARSRC = $(LINEAR)/src/particles.cpp
LINEARDEPS = $(LINEARSRC) $(wildcard $(LINEAR)/include/*.h)

# Correctness tests: no input needed
CHECKS = test_basis_gradient test_cell_assignment test_p2gd_g2pd test_shg

# Mass conservation: need mass.json
MASS = test_mass_quadgrid test_mass_quadgrid_linear

# Depth reconstructed from the grid (sources in test_projected_height/)
HEIGHT = $(basename $(notdir $(wildcard test_projected_height/*.cpp)))

TESTS = $(CHECKS) $(MASS) $(HEIGHT)

vpath %.cpp test_projected_height

all : $(TESTS)

$(TESTS) : % : build/%

build/test_mass_quadgrid_linear : test_mass_quadgrid_linear.cpp $(LINEARDEPS) | build
	$(CXX) $(CXXFLAGS) -I$(LINEAR)/include $(JSONINC) $(TIMERINC) $< $(LINEARSRC) $(TIMERSRC) -o $@

build/% : %.cpp $(LIBDEPS) | build
	$(CXX) $(CXXFLAGS) -I$(ROOT)/include $(JSONINC) $(TIMERINC) $< $(LIBSRC) $(TIMERSRC) -o $@

build :
	mkdir -p build

check : $(CHECKS)
	@for t in $(CHECKS); do echo "== $$t"; ./build/$$t || exit 1; done

clean :
	$(RM) -r build

.PHONY : all check clean $(TESTS)
