#!/bin/bash

# Slurm job options (name, compute nodes, job time)
#SBATCH --job-name=automaton
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=36

#SBATCH --error=loop_error.txt

#SBATCH --account=m24oc-s1923863
# We use the "standard" partition as we are running on CPU nodes
#SBATCH --partition=standard
# We use the "short" QoS as our runtime is less than20 mins 
#SBATCH --qos=short
#SBATCH --time=00:20:00

module load intel-20.4/compilers
module load intel-20.4/vtune
module load mpt

cd $SLURM_SUBMIT_DIR

export SRUN_CPUS_PER_TASK=$SLURM_CPUS_PER_TASK
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OMP_PROC_BIND=close
export OMP_PLACES="{0},{1},{2},{3},{4},{5},{6},{7},{8},{9},{10},{11},{12},{13},{14},{15},{16},{17},{18},{19},{20},{21},{22},{23},{24},{25},{26},{27},{28},{29},{30},{31},{32},{33},{34},{35}"

vtune -collect=memory-access -r vtune_Memo_result_fp_csr_o ./profiling_program fp 10000 00.csv







