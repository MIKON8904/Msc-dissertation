#include <Morpheus_Core.hpp>
#include <omp.h>
#include <mpi.h>
#include <string>
#include <stdio.h>
#include <stdlib.h>
#include <nvToolsExt.h>

#include <filesystem>
#include <vector>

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
    Morpheus::CooMatrix<double, Kokkos::HostSpace>& coo,
    Morpheus::DiaMatrix<double, Kokkos::HostSpace>& dia_out) {

    using index_array_type = typename Morpheus::DiaMatrix<double, Kokkos::HostSpace>::index_array_type;
    using value_array_type = typename Morpheus::DiaMatrix<double, Kokkos::HostSpace>::value_array_type;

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
    const Morpheus::DenseVector<double, Kokkos::Cuda, Kokkos::MemoryTraits<Kokkos::Unmanaged>>& a,
    const Morpheus::DenseVector<double, Kokkos::Cuda, Kokkos::MemoryTraits<Kokkos::Unmanaged>>& b,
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
    std::string output_filename = "experiment_results.csv"; 
    int iter = 1;

    
    
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <input_directory> <iteration_count> [output_csv_filename]" << std::endl;
        return 1;
    }

    if (argc >= 4) {
    output_filename = std::string(argv[3]);
    }

    input_dir = std::string(argv[1]);
    iter = std::stoi(argv[2]);
    std::ofstream result_csv(output_filename);
    result_csv << "Matrix,COO_Time,RCM_COO_Time,CSR_Time,RCM_CSR_Time,DIA_Time,RCM_DIA_Time\n";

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

    setenv("OMP_PROC_BIND", "false", 1);
    setenv("OMP_PLACES", "cores", 1);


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
    using Matrix = Morpheus::CooMatrix<double, Kokkos::Cuda>;
    using DynamicMatrix = Morpheus::DynamicMatrix<double, Kokkos::Cuda>;
    using Vector = Morpheus::DenseVector<double, Kokkos::Cuda, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
    using TemVector = Morpheus::DenseVector<double, Kokkos::Cuda>;
    using index_array_type = typename Matrix::index_array_type;
    using value_array_type = typename Matrix::value_array_type;
    using HostMatrix = Morpheus::CooMatrix<double, Morpheus::Serial>;

    using DevMatrix = Morpheus::DiaMatrix<double, Morpheus::DefaultExecutionSpace>;

    // Processing each file in the folders
    for(const auto& files : all_files){
        std::cout << "\n === Processing:" << files.original << "===\n" << std::endl;;
        // COO as rading form
        HostMatrix h_coo, h_coo2, h_P, h_PI;
        Morpheus::CsrMatrix<double, Morpheus::Serial> h_csr, h_csr2;
        Morpheus::DiaMatrix<double, Morpheus::Serial> h_dia, h_dia2;


        Morpheus::IO::read_matrix_market_file(h_coo, files.original);
        Morpheus::IO::read_matrix_market_file(h_coo2, files.reordered);
        Morpheus::IO::read_matrix_market_file(h_P, files.perm);
        Morpheus::IO::read_matrix_market_file(h_PI, files.inv_perm);

        Morpheus::convert<Morpheus::Serial>(h_coo,h_csr);
        Morpheus::convert<Morpheus::Serial>(h_coo2,h_csr2);
        Morpheus::convert<Morpheus::Serial>(h_coo,h_dia);
        Morpheus::convert<Morpheus::Serial>(h_coo2,h_dia2);

        // Upload to device COO
        auto coo = Morpheus::create_mirror_container<Morpheus::Cuda>(h_coo);
        auto coo2 = Morpheus::create_mirror_container<Morpheus::Cuda>(h_coo2);
        auto P = Morpheus::create_mirror_container<Morpheus::Cuda>(h_P);
        auto PI = Morpheus::create_mirror_container<Morpheus::Cuda>(h_PI);
        Morpheus::copy(h_coo,coo);
        Morpheus::copy(h_coo2,coo2);
        Morpheus::copy(h_P,P);
        Morpheus::copy(h_PI,PI);


        // Upload to device CSR
        auto csr = Morpheus::create_mirror_container<Morpheus::Cuda>(h_csr);
        auto csr2 = Morpheus::create_mirror_container<Morpheus::Cuda>(h_csr2);
        Morpheus::copy(h_csr,csr);
        Morpheus::copy(h_csr2,csr2);

        // Upload to device DIA

        auto dia = Morpheus::create_mirror_container<Kokkos::Cuda>(h_dia);
        auto dia2 = Morpheus::create_mirror_container<Kokkos::Cuda>(h_dia2);
        Morpheus::copy(h_dia,dia);
        Morpheus::copy(h_dia2,dia2);
    
        // std::cout << "dia rows: " << dia.nrows() << "\n";
        // std::cout << "dia cols: " << dia.ncols() << "\n";
        // std::cout << "dia nnz:  " << dia.nnnz() << "\n";




        int N = coo.nrows();

        TemVector morpheus_vec(N, 2.34);

        TemVector y1(N, 0.0);
        TemVector y2(N, 0.0);
        TemVector y3(N, 0.0);
        TemVector y4(N, 0.0);
        TemVector y5(N, 0.0);





        // COO SpMV

        double start, end;

        cudaEvent_t cstart, cstop;
        cudaEventCreate(&cstart);
        cudaEventCreate(&cstop);


        cudaEventRecord(cstart);
        nvtxRangePushA("COO Multiply Loop");
        for(int i=0; i<iter; i++){
            Morpheus::multiply<Morpheus::Cuda>(coo, morpheus_vec, y1);
        }
        cudaEventRecord(cstop);
        nvtxRangePop(); 
        cudaEventSynchronize(cstop);
        float time_coo = 0;
        cudaEventElapsedTime(&time_coo, cstart, cstop);
        time_coo /= 1000.0f;

        Morpheus::multiply<Morpheus::Cuda>(P, morpheus_vec, y2);
        cudaEventRecord(cstart);
        nvtxRangePushA("Reordered COO Multiply");
        for(int i=0; i<iter; i++){
            Morpheus::multiply<Morpheus::Cuda>(coo2, y2, y3);
        }
        nvtxRangePop();
        cudaEventRecord(cstop);
        cudaEventSynchronize(cstop);
        Morpheus::multiply<Morpheus::Cuda>(PI, y3, y4);

        float time_rcm_coo = 0;
        cudaEventElapsedTime(&time_rcm_coo, cstart, cstop);
        time_rcm_coo /= 1000.0f;

        // // CSR SpMv


        // cudaEventRecord(cstart);
        // for(int i=0; i<iter; i++){
        //     Morpheus::multiply<Morpheus::Cuda>(csr, morpheus_vec, y1);
        // }
        // cudaEventRecord(cstop);
        // cudaEventSynchronize(cstop);
        // float time_csr = 0;
        // cudaEventElapsedTime(&time_csr, cstart, cstop);
        // time_csr /= 1000.0f;

        // Morpheus::multiply<Morpheus::Cuda>(P, morpheus_vec, y2);
        // cudaEventRecord(cstart);
        // for(int i=0; i<iter; i++){
        //     Morpheus::multiply<Morpheus::Cuda>(csr2, y2, y3);
        // }
        // cudaEventRecord(cstop);
        // cudaEventSynchronize(cstop);
        // Morpheus::multiply<Morpheus::Cuda>(PI, y3, y4);

        // float time_rcm_csr = 0;
        // cudaEventElapsedTime(&time_rcm_csr, cstart, cstop);
        // time_rcm_csr /= 1000.0f;    
        // // DIA SpMV test



        // cudaEventRecord(cstart);
        // for(int i=0; i<iter; i++){
        //     Morpheus::multiply<Morpheus::Cuda>(dia, morpheus_vec, y1);
        // }        
        // cudaEventRecord(cstop);
        // cudaEventSynchronize(cstop);
        // float time_dia = 0;
        // cudaEventElapsedTime(&time_dia, cstart, cstop);
        // time_dia /= 1000.0f;    

        // Morpheus::multiply<Morpheus::Cuda>(P, morpheus_vec, y2);
        // cudaEventRecord(cstart);
        // for(int i=0; i<iter; i++){
        //     Morpheus::multiply<Morpheus::Cuda>(dia2, y2, y3);
        // }
        // cudaEventRecord(cstop);
        // cudaEventSynchronize(cstop);
        // Morpheus::multiply<Morpheus::Cuda>(PI, y3, y4);
        // float time_rcm_dia = 0;
        // cudaEventElapsedTime(&time_rcm_dia, cstart, cstop);
        // time_rcm_dia /= 1000.0f;

        // result_csv << fs::path(files.original).stem().string() << ","
        //    << time_coo << "," << time_rcm_coo << ","
        //    << time_csr << "," << time_rcm_csr << ","
        //    << time_dia << "," << time_rcm_dia << "\n";

    }

    result_csv.close();

    }
    
    Morpheus::finalize();

    std::cout<< "Processing Over" << std::endl;
    
    return 0;
}