# Investigating the impact of partitioning methods on SpMV performance

## **Overview**
This repository contains the implementation and analysis for the project **Investigating the impact of partitioning methods on SpMV performance**. The project explores the factors that influence SpMV performance and analyze how different partitioning strategies impact its efficiency. Specifically, we aim to understand how variations in data distribution, storage format, and hardware-aware optimizations affect execution time..

## **Repository Structure**
~~~
/project-root
├── data/          # Contains all the datasets used for the experiments.
├── reordering/    # Source code for the reordering algorithms (RCM and Metis).
├── report/        # Contains the backup for dissertation report.
├── result/        # Experimental data obtained from CPU and GPU tests.
├── src/           # Experiment program.
└── README.md      # This document.
~~~



## **Installation**

### **Prerequisites**
This project requires **Kokkos** and **Morpheus** to be installed. Please follow the official installation guide provided at:
- **Kokkos & Morpheus Installation Guide**: [BUILD.md](https://github.com/ElsevierSoftwareX/SOFTX-D-23-00078/blob/develop/BUILD.md)

## **Usage**

The implementation of this project is divided into two parts: the reordering algorithms and the code for the SpMV experiments.



## Reordering Program



## RCM

The RCM reordering program can be run on any platform that supports SciPy. To use the program, the required dependencies must first be downloaded.

~~~
pip install -r requirements.txt
~~~

Place the matrices to be reordered into the `input_directory` folder, and ensure they are all in the `.mtx` format.

Run

~~~
python rcm.py <input_directory> <output_directory>
~~~

The program will read all `.mtx` matrix files from the `<input_directory>`, perform RCM reordering, and save the corresponding RCM-reordered matrix, permutation array, and inverse permutation array to the `<output_directory>`.

Example output should look like:

~~~
============================================================
Processing: c-41.mtx
============================================================
Successfully read: example\c-41.mtx
Original matrix shape: (9769, 9769), NNZ: 101745, Format: coo
Applying Reverse Cuthill-McKee algorithm...
RCM permutation generated: [4171 4322 4204 1206 1207 4138  948  949 4214 3009]... (first 10 elements)
Reordered matrix shape: (9769, 9769), NNZ: 101745
Reordered matrix saved to: out\reordered_c-41.mtx
Permutation matrix saved to: out\reordered_c-41_perm.mtx
Inverse permutation matrix saved to: out\reordered_c-41_inv_perm.mtx

============================================================
Processing complete.
All outputs are saved in: out
============================================================
~~~



## Metis

The Metis program must be run on either Cirrus or Archer2. First, you need to ensure that the Metis module is loaded successfully.

~~~
module load metis
~~~

Then, you can use the `Makefile` to compile and run the program.

~~~
make
./metis_reorder <input_directory> <output_directory> <number_of_partitions>
~~~

Or you can submit by the slurm on Cirrus

~~~
sbatch metis_submit.slurm
~~~

Example output should look like:

~~~
Processing windtunnel_evap2d.mtx with 128 partitions...
Reordered matrix written to dataset_metis_small_128/reordered_windtunnel_evap2d.mtx
Permutation matrix P written to dataset_metis_small_128/reordered_windtunnel_evap2d_perm.mtx
Permutation transpose matrix P_T written to dataset_metis_small_128/reordered_windtunnel_evap2d_inv_perm.mtx
Processing eurqsa.mtx with 128 partitions...
Reordered matrix written to dataset_metis_small_128/reordered_eurqsa.mtx
Permutation matrix P written to dataset_metis_small_128/reordered_eurqsa_perm.mtx
Permutation transpose matrix P_T written to dataset_metis_small_128/reordered_eurqsa_inv_perm.mtx
~~~





## SpMV Program



### **Loading modules for the CPU program on Cirrus**

```
bashCopyEditmodule load cmake
module load intel-20.4/compilers
module load mpt
```

### Loading modules for the CPU program on Archer2

~~~
module load PrgEnv-gnu
module load mpt
~~~

### Loading modules for the GPU proram on Cirrus

~~~
module load nvidia/nvhpc/22.11
module load gcc
~~~

### Loading modules for the GPU proram on Archer2

~~~
module load PrgEnv-amd
module load rocm
module load craype-accel-amd-gfx90a
module load craype-x86-milan
module load gcc
~~~



### Compile and Run

~~~
make
./SpMV <input_directory> <iteration> <seed> <output_csv_path>
~~~

Or submit by slurm

~~~
sbatch morpheus.slurm
~~~

