#!/bin/bash

# Slurm job options (name, compute nodes, job time)
#SBATCH --job-name=morpheus
#SBATCH --gres=gpu:1  

#SBATCH --error=loop_error.txt

#SBATCH --account=m24oc-s1923863
# We use the "standard" partition as we are running on CPU nodes
#SBATCH --partition=gpu
# We use the "short" QoS as our runtime is less than20 mins 
#SBATCH --qos=short
#SBATCH --time=00:20:00

module load nvidia/nvhpc/22.11   
module load gcc/10.2.0
module load mpt

cd $SLURM_SUBMIT_DIR

export OMP_NUM_THREADS=1
EXECUTABLE=./test_program
PROFILE_OUT=morpheus_profile.ncu-rep
ARGS="metis-dataset-wide 10 metis-output-large/10-metis-result-gpu-wide.csv"

srun -n 1 ncu --launch-skip=0 --launch-count=999 --kernel-name regex:.*spmv_dia_kernel.* ./test_program test-dataset 1 metis-output-large/10-metis-result-gpu-wide.csv





