
#include "math/operations/auxiliary/trsm_trirhs_chunk_splitrhs.h"

#include "math/primitives_new/allocator_new.h"
#include "basis/utilities/stacktimer.h"



namespace espreso {
namespace math {
namespace operations {



template<typename T, typename I>
void trsm_trirhs_chunk_splitrhs<T,I>::set_config(config cfg_)
{
    cfg = cfg_;

    set_config_called = true;
}



template<typename T, typename I>
void trsm_trirhs_chunk_splitrhs<T,I>::set_range(size_t rhs_start_, size_t rhs_end_)
{
    rhs_start = rhs_start_;
    rhs_end = rhs_end_;
    rhs_size = rhs_end - rhs_start;

    set_range_called = true;
}



template<typename T, typename I>
void trsm_trirhs_chunk_splitrhs<T,I>::set_L_sp(MatrixCsxView_new<T,I> * L_sp_)
{
    if(L_sp != nullptr) eslog::error("matrix L_sp is already set\n");

    L_sp = L_sp_;
}



template<typename T, typename I>
void trsm_trirhs_chunk_splitrhs<T,I>::set_L_dn(MatrixDenseView_new<T> * L_dn_)
{
    if(L_dn != nullptr) eslog::error("matrix L_dn is already set\n");

    L_dn = L_dn_;
}



template<typename T, typename I>
void trsm_trirhs_chunk_splitrhs<T,I>::set_X(MatrixDenseView_new<T> * X_)
{
    if(X != nullptr) eslog::error("matrix X is already set\n");

    X = X_;
}



template<typename T, typename I>
void trsm_trirhs_chunk_splitrhs<T,I>::set_X_colpivots(VectorDenseView_new<I> * X_colpivots_)
{
    if(X_colpivots != nullptr) eslog::error("matrix X_colpivots is already set\n");

    X_colpivots = X_colpivots_;
}



template<typename T, typename I>
void trsm_trirhs_chunk_splitrhs<T,I>::preprocess()
{
    stacktimer::push("trsm_trirhs_chunk_splitrhs::preprocess");

    if(preprocess_called) eslog::error("preprocess was already called\n");
    if(!set_config_called) eslog::error("config is not set\n");
    if(!set_range_called) eslog::error("range is not set\n");
    if(L_sp == nullptr) eslog::error("matrix L_sp is not set\n");
    if(L_dn == nullptr) eslog::error("matrix L_dn is not set\n");
    if(X == nullptr) eslog::error("matrix X is not set\n");
    if(X_colpivots == nullptr) eslog::error("B colpivots is not set\n");
    if(!L_sp->ator->is_data_accessible_cpu()) eslog::error("matrix L_sp must be cpu-accessible\n");
    if(!L_dn->ator->is_data_accessible_cpu()) eslog::error("matrix L_dn must be cpu-accessible\n");
    if(!X->ator->is_data_accessible_cpu()) eslog::error("matrix X must be cpu-accessible\n");
    if(!X_colpivots->ator->is_data_accessible_cpu()) eslog::error("matrix X_colpivots must be cpu-accessible\n");
    if(L_sp->nrows != L_sp->ncols) eslog::error("matrix L_sp must be square\n");
    if(L_dn->nrows != L_dn->ncols) eslog::error("matrix L_dn must be square\n");
    if(L_sp->nrows != X->nrows) eslog::error("incompatible matrix sizes\n");
    if(L_sp->prop.uplo != 'L') eslog::error("matrix L_sp must have uplo=L\n");
    if(L_dn->prop.uplo != 'L') eslog::error("matrix L_dn must have uplo=L\n");

    k_start = X_colpivots->vals[rhs_start];
    k_end = L_sp->nrows;
    k_size = k_end - k_start;

    sub_X.set_view(k_size, rhs_size, X->ld, X->order, nullptr, AllocatorCPU_new::get_singleton());
    op_submatrix_X.set_matrix_src(X);
    op_submatrix_X.set_matrix_dst(&sub_X);
    op_submatrix_X.set_bounds(k_start, k_end, rhs_start, rhs_end);

    if(cfg.factor_spdn == 'S') {
        op_submatrix_L_sp.set_matrix_src(L_sp);
        op_submatrix_L_sp.set_dst_order(cfg.factor_order_sp);
        op_submatrix_L_sp.set_matrix_dst(&sub_L_sp);
        op_submatrix_L_sp.set_bounds(k_start, k_end, k_start, k_end);
        op_submatrix_L_sp.preprocess();
        size_t nnz = op_submatrix_L_sp.get_dst_nnz();

        sub_L_sp.set(k_size, k_size, nnz, cfg.factor_order_sp, AllocatorCPU_new::get_singleton());
        sub_L_sp.prop.diag = L_sp->prop.diag;
        sub_L_sp.prop.uplo = L_sp->prop.uplo;

        op_trsm_sp.set_system_matrix(&sub_L_sp);
        op_trsm_sp.set_rhs_matrix(&sub_X);
        op_trsm_sp.set_solution_matrix(&sub_X);
    }
    if(cfg.factor_spdn == 'D') {
        sub_L_dn.set_view(k_size, k_size, L_dn->ld, L_dn->order, nullptr, AllocatorCPU_new::get_singleton());
        sub_L_dn.prop.diag = L_dn->prop.diag;
        sub_L_dn.prop.uplo = L_dn->prop.uplo;

        op_submatrix_L_dn.set_matrix_src(L_dn);
        op_submatrix_L_dn.set_matrix_dst(&sub_L_dn);
        size_t dense_k_start = L_dn->nrows - k_size;
        op_submatrix_L_dn.set_bounds(dense_k_start, L_dn->nrows, dense_k_start, L_dn->nrows);

        op_trsm_dn.set_system_matrix(&sub_L_dn);
        op_trsm_dn.set_rhs_sol(&sub_X);
    }

    stacktimer::pop();

    preprocess_called = true;
}



template<typename T, typename I>
void trsm_trirhs_chunk_splitrhs<T,I>::perform()
{
    stacktimer::push("trsm_trirhs_chunk_splitrhs::perform");

    if(!preprocess_called) eslog::error("preprocess was not called\n");

    op_submatrix_X.perform();

    if(cfg.factor_spdn == 'S') {
        sub_L_sp.alloc();
        op_submatrix_L_sp.perform();
        op_trsm_sp.perform();
        sub_L_sp.free();
    }
    if(cfg.factor_spdn == 'D') {
        op_submatrix_L_dn.perform();
        op_trsm_dn.perform();
    }

    stacktimer::pop();
}



#define INSTANTIATE_T_I(T,I) \
template class trsm_trirhs_chunk_splitrhs<T,I>;

    #define INSTANTIATE_T(T) \
    INSTANTIATE_T_I(T,int32_t) \
    /* INSTANTIATE_T_I(T,int64_t) */

        #define INSTANTIATE \
        /* INSTANTIATE_T(float) */ \
        INSTANTIATE_T(double) \
        /* INSTANTIATE_T(std::complex<float>) */ \
        INSTANTIATE_T(std::complex<double>)

            INSTANTIATE

        #undef INSTANTIATE
    #undef INSTANTIATE_T
#undef INSTANTIATE_T_I



}
}
}
