#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import argparse
import numpy as np
import scipy.io
import scipy.sparse
import scipy.sparse.csgraph


def reorder_matrix_rcm(matrix_market_path, output_matrix_path=None):
    """
    Reads a matrix from a Matrix Market file, reorders it using RCM,
    and saves the reordered matrix and its permutation matrices.
    """
    try:
        original_matrix_coo = scipy.io.mmread(matrix_market_path)
        print(f"Successfully read: {matrix_market_path}")
        print(f"Original matrix shape: {original_matrix_coo.shape}, "
              f"NNZ: {original_matrix_coo.nnz}, "
              f"Format: {original_matrix_coo.format}")

        if original_matrix_coo.shape[0] != original_matrix_coo.shape[1]:
            print("Warning: RCM is typically applied to square matrices.")

    except FileNotFoundError:
        print(f"Error: File not found at {matrix_market_path}")
        return None, None
    except Exception as e:
        print(f"Error reading Matrix Market file: {e}")
        return None, None

    original_matrix_csr = original_matrix_coo.tocsr()

    print("Applying Reverse Cuthill-McKee algorithm...")
    rcm_permutation = scipy.sparse.csgraph.reverse_cuthill_mckee(
        original_matrix_csr, symmetric_mode=True
    )
    print(f"RCM permutation generated: {rcm_permutation[:10]}... (first 10 elements)")

    reordered_matrix_csr = original_matrix_csr[rcm_permutation, :]
    reordered_matrix_csr = reordered_matrix_csr[:, rcm_permutation]
    print(f"Reordered matrix shape: {reordered_matrix_csr.shape}, "
          f"NNZ: {reordered_matrix_csr.nnz}")

    if output_matrix_path:
        # Save the reordered matrix
        try:
            scipy.io.mmwrite(output_matrix_path, reordered_matrix_csr,
                             comment="Reordered by SciPy RCM",
                             field="pattern" if original_matrix_coo.dtype == bool else "real")
            print(f"Reordered matrix saved to: {output_matrix_path}")
        except Exception as e:
            print(f"Error saving reordered matrix: {e}")

        # Save the permutation and inverse permutation matrices
        try:
            perm_matrix_path = os.path.splitext(output_matrix_path)[0] + "_perm.mtx"
            inv_perm_matrix_path = os.path.splitext(output_matrix_path)[0] + "_inv_perm.mtx"
            N = len(rcm_permutation)

            # Permutation matrix P: A_reordered = P * A * P^T
            perm_rows = np.arange(N)
            perm_cols = rcm_permutation
            perm_coo = scipy.sparse.coo_matrix((np.ones(N), (perm_rows, perm_cols)), shape=(N, N))

            # Inverse permutation matrix P^T
            inv_rows = rcm_permutation
            inv_cols = np.arange(N)
            inv_perm_coo = scipy.sparse.coo_matrix((np.ones(N), (inv_rows, inv_cols)), shape=(N, N))

            # Save P
            scipy.io.mmwrite(perm_matrix_path, perm_coo,
                             comment="Permutation matrix P for RCM (A_reordered = P*A*P^T)",
                             field="pattern")
            print(f"Permutation matrix saved to: {perm_matrix_path}")

            # Save P^T (the inverse)
            scipy.io.mmwrite(inv_perm_matrix_path, inv_perm_coo,
                             comment="Inverse permutation matrix P^T for RCM",
                             field="pattern")
            print(f"Inverse permutation matrix saved to: {inv_perm_matrix_path}")
        except Exception as e:
            print(f"Error saving permutation matrices: {e}")

    return reordered_matrix_csr, rcm_permutation


def main():
    """
    Main function to parse command-line arguments and process matrices.
    """
    parser = argparse.ArgumentParser(
        description="""
        Applies the Reverse Cuthill-McKee (RCM) algorithm to all sparse matrices
        in a given input folder and saves the reordered matrices and permutation 
        matrices to an output folder.
        """,
        formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument("input_folder", help="Path to the folder containing input .mtx files.")
    parser.add_argument("output_folder", help="Path to the folder where output files will be saved.")
    args = parser.parse_args()

    input_dir = args.input_folder
    output_dir = args.output_folder

    os.makedirs(output_dir, exist_ok=True)

    for filename in sorted(os.listdir(input_dir)):
        if filename.endswith(".mtx"):
            matrix_file = os.path.join(input_dir, filename)
            base_name = os.path.splitext(filename)[0]

            print(f"\n{'=' * 60}")
            print(f"Processing: {filename}")
            print(f"{'=' * 60}")

            output_matrix_file = os.path.join(output_dir, f"reordered_{base_name}.mtx")

            try:
                reorder_matrix_rcm(
                    matrix_file,
                    output_matrix_path=output_matrix_file,
                )
            except Exception as e:
                print(f"\n[FATAL ERROR] Failed to process {filename}: {e}\n")

    print(f"\n{'=' * 60}")
    print("Processing complete.")
    print(f"All outputs are saved in: {output_dir}")
    print(f"{'=' * 60}")


if __name__ == "__main__":
    main()