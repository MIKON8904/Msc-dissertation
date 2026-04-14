/**
 * metis_reorder.c
 *
 * Reads a Matrix Market (.mtx) file, converts it to an adjacency graph,
 * applies METIS_PartGraphKway for k-way partitioning, and writes out
 * the reordered matrix based on partition groups.
 *
 * Additionally outputs permutation matrix P and its transpose P_T.
 *
 * Dependencies:
 * - METIS (https://github.com/KarypisLab/METIS)
 * - mmio.h / mmio.c (Matrix Market I/O tools)
 */

#include <dirent.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <metis.h>
#include "mmio.h"

#define MAX_LINE 2048
int NPARTS = 8;  // number of partitions (adjustable)

int read_mtx_to_csr(const char* filename, idx_t** xadj, idx_t** adjncy, idx_t* nvtxs, int** ai, int** aj, double** avals, int* nnz) {
    FILE* f;
    MM_typecode matcode;
    int M, N, nz;
    int i, *ii, *jj;
    double* vv;

    if ((f = fopen(filename, "r")) == NULL) {
        fprintf(stderr, "Error: Cannot open file %s\n", filename);
        return -1;
    }

    if (mm_read_banner(f, &matcode) != 0) {
        fprintf(stderr, "Could not process Matrix Market banner.\n");
        return -1;
    }

    if (!mm_is_matrix(matcode) || !mm_is_sparse(matcode)) {
        fprintf(stderr, "Only sparse matrices supported.\n");
        return -1;
    }

    if (mm_read_mtx_crd_size(f, &M, &N, &nz) != 0) {
        fprintf(stderr, "Could not read matrix size.\n");
        return -1;
    }

    if (M != N) {
        fprintf(stderr, "Matrix must be square for graph interpretation.\n");
        return -1;
    }

    *nvtxs = M;
    *nnz = nz;
    ii = (int*)malloc(nz * sizeof(int));
    jj = (int*)malloc(nz * sizeof(int));
    vv = (double*)malloc(nz * sizeof(double));
    *ai = ii;
    *aj = jj;
    *avals = vv;

    for (i = 0; i < nz; i++) {
        int row, col;
        double val = 1.0;
        if (mm_is_pattern(matcode)) {
            fscanf(f, "%d %d\n", &row, &col);
        } else {
            fscanf(f, "%d %d %lf\n", &row, &col, &val);
        }
        ii[i] = row - 1;
        jj[i] = col - 1;
        vv[i] = val;
    }
    fclose(f);

    int* degree = (int*)calloc(M, sizeof(int));
    for (i = 0; i < nz; i++) {
        if (ii[i] != jj[i]) {
            degree[ii[i]]++;
            degree[jj[i]]++;
        }
    }

    *xadj = (idx_t*)malloc((M + 1) * sizeof(idx_t));
    *adjncy = (idx_t*)malloc(2 * nz * sizeof(idx_t));

    (*xadj)[0] = 0;
    for (i = 1; i <= M; i++) {
        (*xadj)[i] = (*xadj)[i - 1] + degree[i - 1];
    }

    memset(degree, 0, M * sizeof(int));
    for (i = 0; i < nz; i++) {
        if (ii[i] != jj[i]) {
            int row = ii[i];
            int col = jj[i];
            (*adjncy)[(*xadj)[row] + degree[row]++] = col;
            (*adjncy)[(*xadj)[col] + degree[col]++] = row;
        }
    }

    free(degree);
    return 0;
}

void reorder_by_partition(idx_t* part, idx_t n, idx_t* perm, idx_t* inv_perm) {
    int* indices = (int*)malloc(n * sizeof(int));
    for (idx_t i = 0; i < n; ++i) indices[i] = i;

    for (idx_t i = 0; i < n - 1; i++) {
        for (idx_t j = i + 1; j < n; j++) {
            if (part[indices[i]] > part[indices[j]]) {
                int tmp = indices[i];
                indices[i] = indices[j];
                indices[j] = tmp;
            }
        }
    }
    for (idx_t i = 0; i < n; ++i) {
        perm[indices[i]] = i;
        inv_perm[i] = indices[i];
    }
    free(indices);
}

void write_permutation_matrix(const char* filename, idx_t* perm, idx_t n) {
    FILE* fout = fopen(filename, "w");
    if (!fout) {
        fprintf(stderr, "Error: Cannot write permutation matrix to %s\n", filename);
        return;
    }
    fprintf(fout, "%%%%MatrixMarket matrix coordinate real general\n");
    fprintf(fout, "%d %d %d\n", (int)n, (int)n, (int)n);
    for (idx_t i = 0; i < n; ++i) {
        fprintf(fout, "%d %d 1.0\n", (int)(i+1), (int)(perm[i] + 1));
    }
    fclose(fout);
    printf("Permutation matrix P written to %s\n", filename);
}

void write_permutation_transpose(const char* filename, idx_t* perm, idx_t n) {
    FILE* fout = fopen(filename, "w");
    if (!fout) {
        fprintf(stderr, "Error: Cannot write permutation transpose matrix to %s\n", filename);
        return;
    }
    fprintf(fout, "%%%%MatrixMarket matrix coordinate real general\n");
    fprintf(fout, "%d %d %d\n", (int)n, (int)n, (int)n);
    for (idx_t i = 0; i < n; ++i) {
        fprintf(fout, "%d %d 1.0\n", (int)(perm[i] + 1), (int)(i + 1));
    }
    fclose(fout);
    printf("Permutation transpose matrix P_T written to %s\n", filename);
}

void reorder_and_write_matrix(const char* output_file, int* ai, int* aj, double* avals, int nnz, idx_t* perm, idx_t n) {
    FILE* fout = fopen(output_file, "w");
    if (!fout) {
        fprintf(stderr, "Error: Cannot open output file %s\n", output_file);
        return;
    }

    fprintf(fout, "%%%%MatrixMarket matrix coordinate real symmetric\n");
    fprintf(fout, "%d %d %d\n", (int)n, (int)n, nnz);

    for (int i = 0; i < nnz; i++) {
        int new_row = perm[ai[i]] + 1;
        int new_col = perm[aj[i]] + 1;
        double val = avals[i];
        fprintf(fout, "%d %d %.16g\n", new_row, new_col, val);
    }
    fclose(fout);
    printf("Reordered matrix written to %s\n", output_file);
}

void process_matrix(
    const char* input_path,
    const char* reordered_path,
    const char* perm_path,
    const char* perm_T_path
) {
    idx_t *xadj, *adjncy;
    idx_t nvtxs;
    int *ai = NULL, *aj = NULL;
    double* avals = NULL;
    int nnz = 0;

    if (read_mtx_to_csr(input_path, &xadj, &adjncy, &nvtxs, &ai, &aj, &avals, &nnz) != 0) {
        fprintf(stderr, "Failed to read %s\n", input_path);
        return;
    }

    idx_t nparts = NPARTS;
    idx_t ncon = 1;
    idx_t* part = (idx_t*)malloc(nvtxs * sizeof(idx_t));
    idx_t objval;

    int ret = METIS_PartGraphKway(
        &nvtxs, &ncon, xadj, adjncy, NULL, NULL, NULL,
        &nparts, NULL, NULL, NULL,
        &objval, part
    );

    if (ret != METIS_OK) {
        fprintf(stderr, "METIS failed on %s\n", input_path);
        free(part);
        return;
    }

    idx_t* perm = (idx_t*)malloc(nvtxs * sizeof(idx_t));
    idx_t* inv_perm = (idx_t*)malloc(nvtxs * sizeof(idx_t));
    reorder_by_partition(part, nvtxs, perm, inv_perm);

    reorder_and_write_matrix(reordered_path, ai, aj, avals, nnz, perm, nvtxs);
    write_permutation_matrix(perm_path, inv_perm, nvtxs);
    write_permutation_transpose(perm_T_path, inv_perm, nvtxs);

    free(xadj); free(adjncy); free(part); free(perm);
    free(ai); free(aj); free(avals); free(inv_perm);
}

int main(int argc, char* argv[]) {
    if (argc != 4) {
        fprintf(stderr, "Usage: %s <input_dir> <output_dir> <nparts>\n", argv[0]);
        return 1;
    }

    const char* input_dir = argv[1];
    const char* output_dir = argv[2];
    int nparts_input = atoi(argv[3]);

    if (nparts_input <= 0) {
        fprintf(stderr, "Error: nparts must be a positive integer\n");
        return 1;
    }

    // Set global or static NPARTS variable
    NPARTS = nparts_input;

    DIR* dir = opendir(input_dir);
    if (!dir) {
        perror("opendir failed");
        return 1;
    }

    struct dirent* entry;
    char input_path[512], output_path[512], perm_path[512], perm_T_path[512];

    while ((entry = readdir(dir)) != NULL) {
        if (entry->d_type == DT_REG && strstr(entry->d_name, ".mtx")) {
            const char* fname = entry->d_name;
            char basename[256];
            strncpy(basename, fname, strcspn(fname, "."));
            basename[strcspn(fname, ".")] = '\0';

            snprintf(input_path, sizeof(input_path), "%s/%s", input_dir, fname);
            snprintf(output_path, sizeof(output_path), "%s/reordered_%s.mtx", output_dir, basename);
            snprintf(perm_path, sizeof(perm_path), "%s/reordered_%s_perm.mtx", output_dir, basename);
            snprintf(perm_T_path, sizeof(perm_T_path), "%s/reordered_%s_inv_perm.mtx", output_dir, basename);

            printf("Processing %s with %d partitions...\n", fname, nparts_input);
            process_matrix(input_path, output_path, perm_path, perm_T_path);
        }
    }

    closedir(dir);
    return 0;
}
