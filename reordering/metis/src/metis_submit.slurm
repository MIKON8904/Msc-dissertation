#!/bin/bash

# Slurm job options (name, compute nodes, job time)
#SBATCH --job-name=metis_partition
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=1

#SBATCH --error=loop_error.txt

#SBATCH --account=m24oc-s1923863
# We use the "standard" partition as we are running on CPU nodes
#SBATCH --partition=standard
# We use the "short" QoS as our runtime is less than20 mins 
#SBATCH --qos=standard
#SBATCH --time=01:00:00

module load intel-20.4/compilers
module load mpt
module load gcc
module load metis

cd $SLURM_SUBMIT_DIR
start_time=$(date +%s)
echo "Job started at: $(date)"
srun ./metis_reorder dataset_metis_med_o dataset_metis_med_128 128
end_time=$(date +%s)
echo "Job finished at: $(date)"

runtime=$((end_time - start_time))
echo "Total runtime: ${runtime} seconds"







