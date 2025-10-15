
#ifndef SRC_MATH_OPERATIONS_AUXILIARY_TRSH_TRIRHS_CHUNK_SPLITFACTOR_H
#define SRC_MATH_OPERATIONS_AUXILIARY_TRSH_TRIRHS_CHUNK_SPLITFACTOR_H

#include "math/primitives_new/matrix_csx_data_new.h"
#include "math/primitives_new/matrix_dense_data_new.h"
#include "math/primitives_new/vector_dense_view_new.h"
#include "math/operations/submatrix_csx_csy.h"
#include "math/operations/submatrix_csx_dny.h"
#include "math/operations/submatrix_csx_csy_prune.h"
#include "math/operations/submatrix_csx_dny_prune.h"
#include "math/operations/submatrix_dnx_dnx_view.h"
#include "math/operations/trsm_csx_dny_dny.h"
#include "math/operations/trsm_dnx_dny.h"
#include "math/operations/gemm_csx_dny_dnz.h"
#include "math/operations/gemm_dnx_dny_dnz.h"
#include "math/operations/submatrix_dnx_dnx_noncontig.h"
#include "math/operations/supermatrix_dnx_dnx_noncontig.h"



namespace espreso {
namespace math {
namespace operations {



template<typename T, typename I>
class trsm_trirhs_chunk_splitfactor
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
    trsm_trirhs_chunk_splitfactor() = default;
    trsm_trirhs_chunk_splitfactor(const trsm_trirhs_chunk_splitfactor &) = delete;
    trsm_trirhs_chunk_splitfactor(trsm_trirhs_chunk_splitfactor &&) = default;
    trsm_trirhs_chunk_splitfactor & operator=(const trsm_trirhs_chunk_splitfactor &) = delete;
    trsm_trirhs_chunk_splitfactor & operator=(trsm_trirhs_chunk_splitfactor &&) = default;
    ~trsm_trirhs_chunk_splitfactor() = default;
public:
    void set_config(config cfg_);
    void set_range(size_t k_start_, size_t k_end_);
    void set_L(MatrixCsxView_new<T,I> * L_);
    void set_X(MatrixDenseView_new<T> * X_);
    void set_X_rowtrails(VectorDenseView_new<I> * X_rowtrails_);
    void preprocess();
    void perform();
private:
    size_t k_start = 0;
    size_t k_end = 0;
    size_t k_size = 0;
    MatrixCsxView_new<T,I> * L = nullptr;
    MatrixDenseView_new<T> * X = nullptr;
    VectorDenseView_new<I> * X_rowtrails = nullptr;
    config cfg;
    bool set_config_called = false;
    bool set_range_called = false;
    bool preprocess_called = false;
    bool prune_rows = false;
    bool prune_cols = false;
    MatrixCsxData_new<T,I> sub_L_top_sp;
    MatrixDenseData_new<T> sub_L_top_dn;
    MatrixDenseView_new<T> sub_X_top;
    MatrixDenseView_new<T> sub_X_bot;
    submatrix_csx_csy<T,I> op_submatrix_L_top_sp;
    submatrix_csx_dny<T,I> op_submatrix_L_top_dn;
    submatrix_dnx_dnx_view<T> op_submatrix_X_top;
    submatrix_dnx_dnx_view<T> op_submatrix_X_bot;
    trsm_csx_dny_dny<T,I> op_trsm_sp;
    trsm_dnx_dny<T> op_trsm_dn;
    MatrixCsxData_new<T,I> sub_L_bot_sp;
    MatrixDenseData_new<T> sub_L_bot_dn;
    std::unique_ptr<submatrix_csx_csy_prune<T,I>> op_sub_L_bot_sp;
    std::unique_ptr<submatrix_csx_dny_prune<T,I>> op_sub_L_bot_dn;
    VectorDenseData_new<I> sub_L_bot_nonempty_rows;
    VectorDenseData_new<I> sub_L_bot_nonempty_cols;
    MatrixDenseData_new<T> sub_X_top_pruned;
    MatrixDenseData_new<T> sub_X_bot_pruned;
    submatrix_dnx_dnx_noncontig<T,I> op_prune_X_top;
    submatrix_dnx_dnx_noncontig<T,I> op_prune_X_bot;
    supermatrix_dnx_dnx_noncontig<T,I> op_deprune_X_bot;
    gemm_csx_dny_dnz<T,I> op_gemm_sp;
    gemm_dnx_dny_dnz<T> op_gemm_dn;
};



}
}
}

#endif /* SRC_MATH_OPERATIONS_AUXILIARY_TRSH_TRIRHS_CHUNK_SPLITFACTOR_H */
