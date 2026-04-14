install morpheus

cmake ../morpheus-1.0.0/ -DCMAKE_CXX_COMPILER=${CXX_COMPILER} -DCMAKE_INSTALL_PREFIX=${MORPHEUS_INSTALL_DIR} -DKokkos_ROOT=${KOKKOS_INSTALL_DIR} -DCMAKE_BUILD_TYPE=Release -DMorpheus_ENABLE_EXAMPLES=Off -DMorpheus_ENABLE_TESTS=Off -DCMAKE_CXX_STANDARD=17

change MSC/GPU/morpheus-1.0.0/core/src/impl/Coo/HIP/Morpheus_Multiply_Impl.hpp Csr/HIP/Morpheus_Multiply_Impl.hpp Dia/HIP/Morpheus_Multiply_Impl.hpp

 const size_type MAX_BLOCKS = Morpheus::Impl::max_active_blocks(
     Kernels::spmv_coo_flat_kernel<index_type, value_type, BLOCK_SIZE>,
     BLOCK_SIZE, 0);

to  const size_type MAX_BLOCKS = 256;