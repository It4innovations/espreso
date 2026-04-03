
#ifndef SRC_GPU_OPERATIONS_AUXILIARY_TRSM_HCSX_DDNY_DDNY_TRI_SPLITFACTOR2_H
#define SRC_GPU_OPERATIONS_AUXILIARY_TRSM_HCSX_DDNY_DDNY_TRI_SPLITFACTOR2_H

#include "math/primitives_new/allocator_new.h"
#include "math/primitives_new/matrix_csx_view_new.h"
#include "math/primitives_new/matrix_dense_view_new.h"
#include "math/primitives_new/vector_dense_view_new.h"
#include "gpu/gpu_management.h"
#include "gpu/gpu_spblas.h"
#include "gpu/gpu_dnblas.h"
#include "gpu/operations/auxiliary/gpu_trsm_trirhs_chunk_splitfactor2.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
class trsm_hcsx_ddny_tri_splitfactor2
{
    // solve A * X = B
public:
    struct config
    {
        struct {
            char algorithm = '_'; // Uniform, Minimum work
            int parameter = 0; // meaning depends on algorithm
        } partition;
        char gpu_factor_order = '_'; // Rowmajor, Colmajor
        char trsm_factor_spdn = '_'; // Sparse, Dense
        char trsm_factor_order = '_'; // Rowmajor, Colmajor
        char gemm_factor_prune = '_'; // No, Rows only, Cols only, All
        char gemm_factor_order_sp = '_'; // Rowmajor, Colmajor
        char gemm_factor_order_dn = '_'; // Rowmajor, Colmajor
        char gemm_spdn_criteria = '_'; // Sparse only, Dense only, fraction of Chunks is sparse, fraction of siZe is sparse, densiTy of factor part
        double gemm_spdn_param = 0;
    };
public:
    trsm_hcsx_ddny_tri_splitfactor2() = default;
    trsm_hcsx_ddny_tri_splitfactor2(const trsm_hcsx_ddny_tri_splitfactor2 &) = delete;
    trsm_hcsx_ddny_tri_splitfactor2(trsm_hcsx_ddny_tri_splitfactor2 &&) = delete;
    trsm_hcsx_ddny_tri_splitfactor2 & operator=(const trsm_hcsx_ddny_tri_splitfactor2 &) = delete;
    trsm_hcsx_ddny_tri_splitfactor2 & operator=(trsm_hcsx_ddny_tri_splitfactor2 &&) = delete;
    ~trsm_hcsx_ddny_tri_splitfactor2() = default;
public:
    void set_config(config cfg_);
    void set_handles(gpu::spblas::handle spblas_handle_, gpu::dnblas::handle dnblas_handle_);
    void set_matrix_h_L(MatrixCsxView_new<T,I> * h_L_);
    void set_matrix_d_X(MatrixDenseView_new<T> * d_X_);
    void set_h_X_pattern(MatrixCsxView_new<T,I> * h_X_pattern_);
    void preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess);
    size_t get_wss_tmp_perform();
    void perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform);
private:
    config cfg;
    gpu::spblas::handle handle_spblas;
    gpu::dnblas::handle handle_dnblas;
    MatrixCsxView_new<T,I> * h_L = nullptr;
    MatrixDenseView_new<T> * d_X = nullptr;
    MatrixCsxView_new<T,I> * h_X_pattern = nullptr;
    size_t wss_tmp_perform = 0;
    bool called_set_config = false;
    bool called_set_handles = false;
    bool called_preprocess = false;
private:
    size_t wss_tmp_factor = 0;
    size_t wss_tmp_reorder = 0;
    size_t wss_tmp_chunks = 0;
    AllocatorWrapper_new ator_wrapper_L_origorder;
    AllocatorWrapper_new ator_wrapper_L_difforder;
    VectorDenseData_new<size_t> partition;
    VectorDenseData_new<I> h_X_colpivots;
    VectorDenseData_new<I> h_X_rowtrails;
    size_t num_chunks = 0;
    std::vector<gpu_trsm_trirhs_chunk_splitfactor2<T,I>> ops_chunks;
    MatrixCsxData_new<T,I> d_L_origorder;
    MatrixCsxData_new<T,I> d_L_difforder;
    MatrixCsxData_new<T,I> * d_L_to_use;
    std::unique_ptr<convert_dcsx_dcsy<T,I>> op_d_L_reorder;
};




}
}
}



#endif /* SRC_GPU_OPERATIONS_AUXILIARY_TRSM_HCSX_DDNY_DDNY_TRI_SPLITFACTOR2_H */
