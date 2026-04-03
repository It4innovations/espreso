
#ifndef SRC_GPU_OPERATIONS_AUXILIARY_GPU_TRSM_TRIRHS_CHUNK_SPLITFACTOR2_H
#define SRC_GPU_OPERATIONS_AUXILIARY_GPU_TRSM_TRIRHS_CHUNK_SPLITFACTOR2_H

#include "math/primitives_new/allocator_new.h"
#include "math/primitives_new.h"
#include "math/operations/submatrix_dnx_dnx_view.h"
#include "gpu/operations/submatrix_dcsx_dcsy.h"
#include "gpu/operations/submatrix_dcsx_ddny.h"
#include "gpu/operations/submatrix_dcsx_dcsy_prune.h"
#include "gpu/operations/submatrix_dcsx_ddny_prune.h"
#include "gpu/operations/submatrix_ddnx_ddnx_noncontig.h"
#include "gpu/operations/supermatrix_ddnx_ddnx_noncontig.h"
#include "gpu/operations/trsm_dcsx_ddny_ddny.h"
#include "gpu/operations/trsm_ddnx_ddny.h"
#include "gpu/operations/gemm_dcsx_ddny_ddnz.h"
#include "gpu/operations/gemm_ddnx_ddny_ddnz.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
class gpu_trsm_trirhs_chunk_splitfactor2
{
public:
    struct config
    {
        char trsm_factor_spdn = '_'; // Sparse, Dense
        char trsm_factor_order = '_'; // Rowmajor, Colmajor
        char gemm_factor_spdn = '_'; // Sparse, Dense
        char gemm_factor_order = '_'; // Rowmajor, Colmajor
        char gemm_factor_prune = '_'; // No, Rows only, Cols only, All
    };
public:
    gpu_trsm_trirhs_chunk_splitfactor2() = default;
    gpu_trsm_trirhs_chunk_splitfactor2(const gpu_trsm_trirhs_chunk_splitfactor2 &) = delete;
    gpu_trsm_trirhs_chunk_splitfactor2(gpu_trsm_trirhs_chunk_splitfactor2 &&) = default;
    gpu_trsm_trirhs_chunk_splitfactor2 & operator=(const gpu_trsm_trirhs_chunk_splitfactor2 &) = delete;
    gpu_trsm_trirhs_chunk_splitfactor2 & operator=(gpu_trsm_trirhs_chunk_splitfactor2 &&) = default;
    ~gpu_trsm_trirhs_chunk_splitfactor2() = default;
public:
    void set_config(config cfg_);
    void set_range(size_t k_start_, size_t k_end_);
    void set_handles(gpu::spblas::handle handle_spblas_, gpu::dnblas::handle handle_dnblas_);
    void set_matrix_d_L(MatrixCsxView_new<T,I> * d_L_);
    void set_matrix_d_X(MatrixDenseView_new<T> * d_X_);
    void set_h_X_rowtrails(VectorDenseView_new<I> * h_X_rowtrails_);
    void preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess);
    size_t get_wss_tmp_perform();
    void perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform);
private:
    config cfg;
    size_t k_start = 0;
    size_t k_end = 0;
    size_t k_size = 0;
    size_t rhs_end = 0;
    gpu::spblas::handle handle_spblas;
    gpu::dnblas::handle handle_dnblas;
    MatrixCsxView_new<T,I> * d_L = nullptr;
    MatrixDenseView_new<T> * d_X = nullptr;
    VectorDenseView_new<I> * h_X_rowtrails = nullptr;
    size_t wss_tmp_perform = 0;
    bool called_set_config = false;
    bool called_set_range = false;
    bool called_set_handles = false;
    bool called_preprocess = false;
private:
    bool gemm_prune_rows = false;
    bool gemm_prune_cols = false;
    size_t wss_tmp_perform_top_linear = 0;
    size_t wss_tmp_perform_top_overlap = 0;
    size_t wss_tmp_perform_top = 0;
    size_t wss_tmp_perform_bot_linear = 0;
    size_t wss_tmp_perform_bot_overlap = 0;
    size_t wss_tmp_perform_bot = 0;
    AllocatorWrapper_new ator_tmp_wrapper;
    MatrixDenseView_new<T> d_sub_X_top;
    MatrixDenseView_new<T> d_sub_X_bot;
    MatrixCsxData_new<T,I> d_sub_L_top_sp;
    MatrixDenseData_new<T> d_sub_L_top_dn;
    MatrixCsxData_new<T,I> d_sub_L_bot_sp;
    MatrixDenseData_new<T> d_sub_L_bot_dn;
    VectorDenseView_new<I> d_sub_L_bot_nonempty_rows;
    VectorDenseView_new<I> d_sub_L_bot_nonempty_cols;
    MatrixDenseData_new<T> d_sub_X_top_pruned;
    MatrixDenseData_new<T> d_sub_X_bot_pruned;
    math::operations::submatrix_dnx_dnx_view<T> op_submatrix_d_X_top;
    math::operations::submatrix_dnx_dnx_view<T> op_submatrix_d_X_bot;
    std::unique_ptr<submatrix_dcsx_dcsy<T,I>> op_d_submatrix_L_top_sp;
    std::unique_ptr<submatrix_dcsx_ddny<T,I>> op_d_submatrix_L_top_dn;
    std::unique_ptr<trsm_dcsx_ddny_ddny<T,I>> op_d_trsm_sp;
    std::unique_ptr<trsm_ddnx_ddny<T>> op_d_trsm_dn;
    std::unique_ptr<submatrix_dcsx_dcsy_prune<T,I>> op_d_submatrix_L_bot_sp;
    std::unique_ptr<submatrix_dcsx_ddny_prune<T,I>> op_d_submatrix_L_bot_dn;
    std::unique_ptr<submatrix_ddnx_ddnx_noncontig<T,I>> op_d_prune_X_top;
    std::unique_ptr<supermatrix_ddnx_ddnx_noncontig<T,I>> op_d_deprune_X_bot;
    std::unique_ptr<gemm_dcsx_ddny_ddnz<T,I>> op_d_gemm_sp;
    std::unique_ptr<gemm_ddnx_ddny_ddnz<T>> op_d_gemm_dn;

    // gemm_hcsx_ddny_ddnz_prune<T,I> op_gemm;
};



}
}
}

#endif /* SRC_GPU_OPERATIONS_AUXILIARY_GPU_TRSM_TRIRHS_CHUNK_SPLITFACTOR2_H */
