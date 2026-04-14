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


srun ./test_program dataset 10 result/result-gpu-wide.csv





