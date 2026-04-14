#!/bin/bash

# Slurm job options (name, compute nodes, job time)
#SBATCH --job-name=morpheus
#SBATCH --gres=gpu:1  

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

cd $SLURM_SUBMIT_DIR

export OMP_NUM_THREADS=1


srun ./SpMV_no_dia_gpu dataset 1000 result/RCM-result-gpu-0.csv





