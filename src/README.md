# Source Code (`src`) Directory

This directory contains the source code, compile scripts, and job submission script files for the project.

## File Descriptions

### 1. Source Code Files
- **`Morpheus_test.c`**  
  A test file that may contain basic SpMV operation test on Morpheus, it defines a matrix and performs a vector multiplication. This file is used for testing whether the Morpheus library is correctly installed.

- **`Matrix_multiply.c`**  
  A file that we used to get the running time of SpMV on a 800*800 matrix on OpenMP setting. Testing the scalability of Morpheus libraries. 

### 2. Build and Execution Files
- **`Makefile`**  
  A build script used to compile the source code and generate the executable files. It defines compilation rules and dependencies.

- **`run.slurm`**  
  A SLURM job submission script for running the program on Cirrus cluster.

### 3. Documentation
- **`README.md`**  
  This file provides an overview of the contents of the `src` directory.