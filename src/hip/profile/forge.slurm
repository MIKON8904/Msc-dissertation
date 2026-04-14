#!/bin/bash

# Slurm job options (name, compute nodes, job time)
#SBATCH --job-name=morpheus
#SBATCH --gpus=1

#SBATCH --error=loop_error.txt

#SBATCH --account=m24oc-s1923863
# We use the "standard" partition as we are running on CPU nodes
#SBATCH --partition=gpu

#SBATCH --qos=gpu-shd
#SBATCH --time=00:20:00

module load PrgEnv-amd
module load rocm
module load craype-accel-amd-gfx90a
module load craype-x86-milan
module load forge

cd $SLURM_SUBMIT_DIR

export OMP_NUM_THREADS=1

export HOME=/work/m24oc/m24oc/s1923863
rocprof --stats ./test_program test_input 10 test_output/10-metis-result-gpu-wide.csv
map --profile ./test_program test_input 10 test_output/10-metis-result-gpu-wide.csv






