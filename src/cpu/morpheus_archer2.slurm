#!/bin/bash

# Slurm job options (name, compute nodes, job time)
#SBATCH --job-name=morpheus
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --ntasks-per-core=1
#SBATCH --threads-per-core=1
#SBATCH --cpus-per-task=32
#SBATCH --error=loop_error.txt

#SBATCH --account=m24oc
# We use the "standard" partition as we are running on CPU nodes
#SBATCH --partition=standard

#SBATCH --qos=standard
#SBATCH --time=00:40:00


module load xthi
module load forge

cd $SLURM_SUBMIT_DIR

export SRUN_CPUS_PER_TASK=$SLURM_CPUS_PER_TASK
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OMP_PROC_BIND=close
export OMP_PLACES=cores

srun xthi
export OMP_SCHEDULE="static"
map --profile ./SpMV_no_dia dataset 1000 798 result/00.csv