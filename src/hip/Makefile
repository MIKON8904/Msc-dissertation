# Makefile for compiling test.c with Morpheus library

# Compiler
CXX = hipcc
# Compiler flags
CXXFLAGS = -O2 -g -std=c++17 --offload-arch=gfx90a -fopenmp -stdlib=libstdc++ \
            -isystem /opt/cray/pe/gcc/11.2.0/snos/include/g++ \
            -isystem /opt/cray/pe/gcc/11.2.0/snos/include/g++/x86_64-suse-linux \
           -I../kokkos-install/include \
           -I../morpheus-install/include \
           -I../morpheus-install/include/morpheus/core

# Linker flags
LDFLAGS = -L../kokkos-install/lib64 \
          -L../morpheus-install/lib64 \
          -lkokkoscore -lmorpheus-core -ldl -fopenmp -lstdc++fs
# Source files
SRCS = SpMV_no_dia_gpu.cpp

# Object files
OBJS = $(SRCS:.cpp=.o)

# Executable name
EXEC = SpMV_no_dia_gpu

# Default target
all: $(EXEC)

# Rule to link the executable
$(EXEC): $(OBJS)
	$(CXX) $(OBJS) -o $(EXEC) $(LDFLAGS)

# Rule to compile source files
%.o: %.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Clean target
clean:
	rm -f $(OBJS) $(EXEC)

.PHONY: all clean