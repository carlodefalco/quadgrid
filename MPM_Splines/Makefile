CXX ?= g++

TARGET := optim_par_corr
SRC := optim_par_corr.cpp ../src/particles.cpp ../tutorial/cdf_timer/src/timer.cpp
OBJ := $(SRC:.cpp=.o)

INCLUDES := -I. -I../include -I../tutorial/cdf_timer/src -I../tutorial/json/single_include/nlohmann 
CXXFLAGS ?= -std=c++20 -O3
LDFLAGS ?=
LDLIBS ?=
TBB_LIBDIR ?=/u/sw/toolchains/gcc-glibc/11.2.0/pkgs/tbb/2021.3.0/lib


DEFS :=


# Enable with: make TRAP_FPE=1
ifeq ($(TRAP_FPE),1)
CXXFLAGS += -DFPE_ABORT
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
ifneq ($(strip $(TBB_LIBDIR)),)
LDFLAGS += -L$(TBB_LIBDIR) -Wl,-rpath,$(TBB_LIBDIR)
endif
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

%.o: %.cpp
	$(CXX) $(CXXFLAGS) $(DEFS) $(INCLUDES) -c $< -o $@

run: $(TARGET)
	./$(TARGET)

clean:
	rm  $(TARGET)

distclean: clean
	rm  $(OBJ)

