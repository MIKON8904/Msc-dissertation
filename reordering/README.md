This directory contains the source code for the reordering algorithms. The RCM algorithm can be run locally. For Metis, it is recommended to run it directly on Archer2 or Cirrus.

## SSgetpy

This is the program we use to download and find suitable datasets, provided by the SuiteSparse Matrix Collection.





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

