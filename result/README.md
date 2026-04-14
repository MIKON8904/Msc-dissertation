This directory contains the experimental data for this project.

Experimental data from the CPU tests are stored in the `CPU` directory, while data from the GPU tests are stored in the `GPU` directory.

### Directory Naming Convention

The folder names follow this format:

`result_<algorithm>_<dataset>`

For example, `result_R_S` represents the results of the RCM algorithm on the small-sized dataset.

### File Naming Convention

The file names follow this format:

`RCM-result-<thread_count>task-<test_number>.csv`

For example, `RCM-result-4task-1.csv` represents the result from the first test run using 4 threads.

> [!WARNING]
> **Important Note**: The output files for both the RCM and Metis algorithms are prefixed with `RCM`. This is a known naming error from the experimental phase that has not yet been corrected. Please refer to the file's directory path to determine which algorithm was actually used.