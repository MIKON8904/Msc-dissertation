# Makefile for compiling test.c with Morpheus library

# Compiler
CXX = ../kokkos-install-gpu/bin/nvcc_wrapper

# Compiler flags
CXXFLAGS = -O2 -g -std=c++17 -arch=sm_70 --expt-extended-lambda -fopenmp \
           -I../kokkos-install-gpu/include \
           -I../morpheus-install-gpu/include \
           -I../morpheus-install-gpu/include/morpheus/core

# Linker flags
LDFLAGS = -L../kokkos-install-gpu/lib64 \
          -L../morpheus-install-gpu/lib64 \
          -lkokkoscore -lmorpheus-core -ldl -fopenmp -lstdc++fs
# Source files
SRCS = SpMV_nvidia_no_dia.cpp

# Object files
OBJS = $(SRCS:.cpp=.o)

# Executable name
EXEC = test_program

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