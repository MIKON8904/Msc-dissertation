#include <Morpheus_Core.hpp>
#include <omp.h>
#include <mpi.h>
#include <string>
#include <stdio.h>
#include <stdlib.h>

#include <filesystem>
#include <vector>

#include <random>
#include <cstddef>
#include <Kokkos_Random.hpp>

#include <numa.h> 

namespace fs = std::filesystem;

struct MatrixFileSet {
    std::string original;
    std::string reordered;
    std::string perm;
    std::string inv_perm;
};

// reading all mtx file in the folder


bool starts_with(const std::string& str, const std::string& prefix) {
    return str.size() >= prefix.size() &&
           str.compare(0, prefix.size(), prefix) == 0;
}

bool ends_with(const std::string& str, const std::string& suffix) {
    return str.size() >= suffix.size() &&
           str.compare(str.size() - suffix.size(), suffix.size(), suffix) == 0;
}

std::vector<MatrixFileSet> collect_matrix_files(const std::string& directory) {
    std::vector<MatrixFileSet> file_sets;

    for (const auto& entry : fs::directory_iterator(directory)) {
        if (!entry.is_regular_file()) continue;

        std::string filename = entry.path().filename().string();
        if (starts_with(filename, "reordered_") || !ends_with(filename, ".mtx")) {
            continue; // Skip already reordered files or non-mtx files
        }

        std::string stem = entry.path().stem().string();       // e.g., "3elt_dual"
        std::string ext = entry.path().extension().string();   // e.g., ".mtx"

        std::string reordered = "reordered_" + stem + ext;
        std::string perm = "reordered_" + stem + "_perm" + ext;
        std::string inv_perm = "reordered_" + stem + "_inv_perm" + ext;

        fs::path base_path = entry.path().parent_path();

        // Check if required files exist
        if (fs::exists(base_path / reordered) &&
            fs::exists(base_path / perm) &&
            fs::exists(base_path / inv_perm)) {
            
            file_sets.push_back({
                entry.path().string(),
                (base_path / reordered).string(),
                (base_path / perm).string(),
                (base_path / inv_perm).string()
            });
        } else {
            std::cerr << "[WARNING] Missing companion files for: " << filename << std::endl;
        }
    }

    return file_sets;
}

void coo_to_dia_manual(
    Morpheus::CooMatrix<double, Kokkos::OpenMP>& coo,
    Morpheus::DiaMatrix<double, Kokkos::OpenMP>& dia_out) {

    using index_array_type = typename Morpheus::DiaMatrix<double, Kokkos::OpenMP>::index_array_type;
    using value_array_type = typename Morpheus::DiaMatrix<double, Kokkos::OpenMP>::value_array_type;

    std::size_t nnz = coo.nnnz(); 
    const std::size_t nrows = coo.nrows();
    const std::size_t ncols = coo.ncols();

    auto row_indices = coo.row_indices();
    auto col_indices = coo.column_indices();
    auto values = coo.values();

    std::set<int> offset_set;

    // Step 1: collect all unique offsets
    for (std::size_t i = 0; i < nnz; ++i) {
        int row = row_indices(i);
        int col = col_indices(i);
        int offset = col - row;

        // Skip invalid (out of bound) entries if needed
        if (col < 0 || col >= (int)ncols)
            continue;

        offset_set.insert(offset);
    }

    // Step 2: map offset -> column index in DIA
    std::map<int, int> offset_to_col;
    std::vector<int> sorted_offsets(offset_set.begin(), offset_set.end());

    for (std::size_t i = 0; i < sorted_offsets.size(); ++i) {
        offset_to_col[sorted_offsets[i]] = i;
    }

    const std::size_t ndiags = sorted_offsets.size();

    // Step 3: allocate offsets and values
    index_array_type dia_offsets(ndiags);
    std::cout << "nrows = " << nrows << ", ndiags = " << ndiags << std::endl;
    value_array_type dia_values(nrows, ndiags);

    // Initialize values to 0
    for (std::size_t i = 0; i < nrows; ++i) {
        for (std::size_t j = 0; j < ndiags; ++j) {
            dia_values(i, j) = 0.0;
        }
    }

    // Fill offset array
    for (std::size_t j = 0; j < ndiags; ++j) {
        dia_offsets(j) = sorted_offsets[j];
    }

    // Step 4: assign values into DIA matrix
    for (std::size_t i = 0; i < nnz; ++i) {
        int row = row_indices(i);
        int col = col_indices(i);
        int offset = col - row;

        // Skip invalid col
        if (col < 0 || col >= (int)ncols)
            continue;

        // If offset not in map (shouldn't happen), skip
        if (offset_to_col.find(offset) == offset_to_col.end())
            continue;

        int diag_col = offset_to_col[offset];
        dia_values(row, diag_col) = values(i);
    }

    // Step 5: construct DIA matrix
    dia_out = Morpheus::DiaMatrix<double, Kokkos::HostSpace>(
        nrows, ncols, ndiags, dia_offsets, dia_values);
}


bool are_vectors_equal(
    const Morpheus::DenseVector<double, Kokkos::OpenMP, Kokkos::MemoryTraits<Kokkos::Unmanaged>>& a,
    const Morpheus::DenseVector<double, Kokkos::OpenMP, Kokkos::MemoryTraits<Kokkos::Unmanaged>>& b,
    double tol = 1e-12)
{
    if (a.size() != b.size()) return false;

    for (std::size_t i = 0; i < a.size(); ++i) {
        if (std::abs(a[i] - b[i]) > tol) {
            std::cout << "Mismatch at index " << i
                      << ": " << a[i] << " vs " << b[i] << std::endl;
            return false;
        }
    }
    return true;
}



int main(int argc, char *argv[]){
    std::string input_dir;
    std::string output_filename = "experiment_results.csv"; // Default value
    int iter = 1;                                          // Default value
    uint64_t seed = 0;                                     // Default value

    // 2. Check for the minimum number of REQUIRED arguments
    if (argc < 4) {
        // Updated Usage string for clarity
        std::cerr << "Usage: " << argv[0] << " <input_directory> <iteration_count> <seed> [output_csv_filename]" << std::endl;
        return 1;
    }

    // 3. Parse ALL required arguments. These will always exist if argc >= 4.
    input_dir = std::string(argv[1]);
    iter = std::stoi(argv[2]);
    seed = std::stoull(argv[3]); // Use stoull to convert the seed

    // 4. Check for and parse the OPTIONAL argument
    if (argc >= 5) {
        output_filename = std::string(argv[4]);
    }

    std::cout << "Input Directory: " << input_dir << std::endl;
    std::cout << "Iterations: " << iter << std::endl;
    std::cout << "Seed: " << seed << std::endl;
    std::cout << "Output File: " << output_filename << std::endl;
    
    std::ofstream result_csv(output_filename);
    result_csv << "Matrix,O_COO_Time,R_COO_Time,O_CSR_Time,R_CSR_Time,O_DIA_Time,R_DIA_Time,Size,Iter\n";

    std::vector<MatrixFileSet> all_files = collect_matrix_files(input_dir);

    std::cout << "[INFO] Found " << all_files.size() << " matrix file set(s) in directory: " << input_dir << std::endl;


    if (all_files.empty()) {
        std::cerr << "No valid matrix file sets found in: " << input_dir << std::endl;
        return 1;
    }
    //

    try {
        // std::stoi attempts the conversion. It's best to convert the C-style
        // string to a C++ std::string first.
        std::string iter_str(argv[2]);
        iter = std::stoi(iter_str);

    } catch (const std::invalid_argument& e) {
        // This exception is thrown if the string is not a valid number (e.g., "hello").
        std::cerr << "Error: Invalid number provided for iteration count: '" << argv[2] << "'" << std::endl;
        std::cerr << "Please provide a valid integer." << std::endl;
        return 1; // Indicate failure

    } catch (const std::out_of_range& e) {
        // This exception is thrown if the number is too large or too small to fit in an int.
        std::cerr << "Error: Iteration count '" << argv[2] << "' is out of range for an integer." << std::endl;
        return 1; // Indicate failure
    }

    // Check if the parsed number is positive
    if (iter <= 0) {
        std::cerr << "Error: Iteration count must be a positive number. You provided: " << iter << std::endl;
        return 1;
    }
    std::cout << "Program will run for " << iter << " iterations." << std::endl;


    double start, end;

    //Reorder vector
    // start = omp_get_wtime();
    // #pragma omp parallel for
    // for (int i = 0; i < N; ++i) {
    //     reordered_vector[i]  = vector[perm[i]];
    // }
    // end = omp_get_wtime();
    // printf("Time for reordering vector: %f\n", end - start);

    
    Morpheus::initialize(argc, argv);
    {
        // Define types clearly
        using Vector = Morpheus::DenseVector<double, Morpheus::OpenMP>;
        using CooMatrix_Host = Morpheus::CooMatrix<double, Morpheus::Serial>;
        using CooMatrix_Device = Morpheus::CooMatrix<double, Morpheus::OpenMP>;
        using CsrMatrix_Host = Morpheus::CsrMatrix<double, Morpheus::Serial>;
        using CsrMatrix_Device = Morpheus::CsrMatrix<double, Morpheus::OpenMP>;

        const double range_low = -50.0;
        const double range_high = 50.0;
        Kokkos::Random_XorShift64_Pool<> rand_pool(seed);

        for(const auto& files : all_files){
            std::cout << "\n === Processing:" << files.original << "===\n" << std::endl;

            // 1. Read all data into HOST-only containers first.
            CooMatrix_Host h_coo, h_coo2, h_P, h_PI;
            Morpheus::IO::read_matrix_market_file(h_coo, files.original);
            Morpheus::IO::read_matrix_market_file(h_coo2, files.reordered);
            Morpheus::IO::read_matrix_market_file(h_P, files.perm);
            Morpheus::IO::read_matrix_market_file(h_PI, files.inv_perm);

            CsrMatrix_Host h_csr, h_csr2;
            Morpheus::convert<Morpheus::Serial>(h_coo, h_csr);
            Morpheus::convert<Morpheus::Serial>(h_coo2, h_csr2);

            int N = h_coo.nrows();


            // Using Direct NUMA API Calls

            
            // Check if NUMA is available
             if (numa_available() < 0) {
                std::cerr << "Warning: NUMA library not available on this system." << std::endl;
            } else {
                std::cout << "[INFO] Forcing interleaved memory policy for device allocations." << std::endl;
                // Force memory allocations to be interleaved across all NUMA nodes
                numa_set_interleave_mask(numa_all_nodes_ptr);
            }

            // 2. Create and convert DEVICE containers. Under the new memory policy,
            // their allocations will be automatically striped across NUMA nodes.
            CooMatrix_Device coo, coo2, P, PI;
            CsrMatrix_Device csr, csr2;

            Morpheus::convert<Morpheus::OpenMP>(h_coo, coo);
            Morpheus::convert<Morpheus::OpenMP>(h_coo2, coo2);
            Morpheus::convert<Morpheus::OpenMP>(h_P, P);
            Morpheus::convert<Morpheus::OpenMP>(h_PI, PI);
            Morpheus::convert<Morpheus::OpenMP>(h_csr, csr);
            Morpheus::convert<Morpheus::OpenMP>(h_csr2, csr2);

            // Restore the default memory policy after allocations are done
            if (numa_available() >= 0) {
                numa_set_localalloc();
            }

            // Vector initialization (your existing parallel code is correct)
            Vector morpheus_vec(N);
            Vector y1(N), y2(N), y3(N), y4(N);

            Kokkos::parallel_for("InitMorpheusVec", N, KOKKOS_LAMBDA(const int i) {
                auto generator = rand_pool.get_state();
                morpheus_vec(i) = generator.drand(range_low, range_high);
                rand_pool.free_state(generator);
            });
            
            // CORRECTED INITIALIZATION for result vectors
            Kokkos::parallel_for("InitResultVectors", N, KOKKOS_LAMBDA(const int i) {
                y1(i) = 0.0;
                y2(i) = 0.0;
                y3(i) = 0.0;
                y4(i) = 0.0;
            });

        // // COO SpMV
        // start = omp_get_wtime();
        // for(int i=0; i<iter; i++){
        //     Morpheus::multiply<Morpheus::OpenMP>(coo, morpheus_vec, y1);
        // }
        // end = omp_get_wtime();
        // double time_coo = end - start;

        // Morpheus::multiply<Morpheus::OpenMP>(P, morpheus_vec, y2);
        // start = omp_get_wtime();
        // for(int i=0; i<iter; i++){
        //     Morpheus::multiply<Morpheus::OpenMP>(coo2, y2, y3);
        // }
        // end = omp_get_wtime();
        // Morpheus::multiply<Morpheus::OpenMP>(PI, y3, y4);

        // double time_reorder_coo = end - start;

        // // CSR SpMv


        // start = omp_get_wtime();
        // for(int i=0; i<iter; i++){
        //     Morpheus::multiply<Morpheus::OpenMP>(csr, morpheus_vec, y1);
        // }
        // end = omp_get_wtime();
        // double time_csr = end - start;

        // Morpheus::multiply<Morpheus::OpenMP>(P, morpheus_vec, y2);
        // start = omp_get_wtime();
        // for(int i=0; i<iter; i++){
        //     Morpheus::multiply<Morpheus::OpenMP>(csr2, y2, y3);
        // }
        // end = omp_get_wtime();
        // Morpheus::multiply<Morpheus::OpenMP>(PI, y3, y4);

        // double time_reorder_csr = end - start;

        // DIA SpMV test



        start = omp_get_wtime();
        for(int i=0; i<iter; i++){
            Morpheus::multiply<Morpheus::OpenMP>(dia, morpheus_vec, y1);
        }        
        end = omp_get_wtime();
        double time_dia = end - start;

        Morpheus::multiply<Morpheus::OpenMP>(P, morpheus_vec, y2);
        start = omp_get_wtime();
        for(int i=0; i<iter; i++){
            Morpheus::multiply<Morpheus::OpenMP>(dia2, y2, y3);
        }
        end = omp_get_wtime();
        Morpheus::multiply<Morpheus::OpenMP>(PI, y3, y4);

        double time_reorder_dia = end - start;

        result_csv << fs::path(files.original).stem().string() << ","
           << "N/A" << "," << "N/A" << ","
           << time_csr << "," << time_reorder_csr << ","
           << time_dia << "," << time_reorder_dia << "," 
           << N << "," << iter << "\n";

    }

    result_csv.close();

    }
    
    Morpheus::finalize();

    std::cout<< "Processing Over" << std::endl;
    
    return 0;
}