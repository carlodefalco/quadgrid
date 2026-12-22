CXX ?= g++

COMMON_SRC := ../src/particles.cpp ../tutorial/cdf_timer/src/timer.cpp
COMMON_OBJ := $(COMMON_SRC:.cpp=.o)

# Main program (used by `make` and `make run`)
TARGET := optim_par_corr
SRC := $(TARGET).cpp $(COMMON_SRC)
OBJ := $(SRC:.cpp=.o)

# Other mains, built with `make <name>` (one target per file <name>.cpp)
EXTRA_TARGETS := optim_par_corr_new debug_front optim_par_corr_7

INCLUDES := -I. -I../include -I../tutorial/cdf_timer/src -I../tutorial/json/single_include/nlohmann 
CXXFLAGS ?= -std=c++20 -O3 # -DJSON_DIAGNOSTICS=1"
LDFLAGS ?=
LDLIBS ?=
TBB_LIBDIR ?=${mkTbbLib}


DEFS :=


# Enable with: make TRAP_FPE=1
ifeq ($(TRAP_FPE),1)
CXXFLAGS += -DFPE_ABORT
endif


# Disable the library assert checks with: make NDEBUG=1
ifeq ($(NDEBUG),1)
DEFS += -DNDEBUG
endif


# Enable with: make USE_DPL=1
ifeq ($(USE_DPL),1)
DEFS += -DUSE_DPL
LDLIBS += -ltbb
endif

# Enable with: make USE_TBB=1 [TBB_LIBDIR=/path/to/tbb/lib]
ifeq ($(USE_TBB),1)
LDLIBS += -ltbb
INCLUDES+=-I${mkTbbInc}
LDFLAGS += -L$(TBB_LIBDIR) -Wl,-rpath,$(TBB_LIBDIR)
endif

# Enable with: make USE_COMPRESSION=1
ifeq ($(USE_COMPRESSION),1)
DEFS += -DUSE_COMPRESSION
LDLIBS += -lboost_iostreams -lz
endif

.PHONY: all clean distclean ditclean run

all: $(TARGET)

$(TARGET): $(OBJ)
	$(CXX) $(LDFLAGS) $^ -o $@ $(LDLIBS)

$(EXTRA_TARGETS): %: %.o $(COMMON_OBJ)
	$(CXX) $(LDFLAGS) $^ -o $@ $(LDLIBS)

%.o: %.cpp
	$(CXX) $(CXXFLAGS) $(DEFS) $(INCLUDES) -c $< -o $@

run: $(TARGET)
	./$(TARGET)

clean:
	rm -f $(TARGET) $(OBJ) $(EXTRA_TARGETS) $(EXTRA_TARGETS:=.o)

distclean: clean


