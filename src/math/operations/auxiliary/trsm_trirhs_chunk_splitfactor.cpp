
#include "math/operations/auxiliary/trsm_trirhs_chunk_splitfactor.h"

#include "math/primitives_new/allocator_new.h"
#include "basis/utilities/stacktimer.h"



namespace espreso {
namespace math {
namespace operations {



template<typename T, typename I>
void trsm_trirhs_chunk_splitfactor<T,I>::set_config(config cfg_)
{
    cfg = cfg_;

    set_config_called = true;
}



template<typename T, typename I>
void trsm_trirhs_chunk_splitfactor<T,I>::set_range(size_t k_start_, size_t k_end_)
{
    k_start = k_start_;
    k_end = k_end_;
    k_size = k_end - k_start;

    set_range_called = true;
}



template<typename T, typename I>
void trsm_trirhs_chunk_splitfactor<T,I>::set_L(MatrixCsxView_new<T,I> * L_)
{
    if(L != nullptr) eslog::error("matrix L is already set\n");

    L = L_;
}



template<typename T, typename I>
void trsm_trirhs_chunk_splitfactor<T,I>::set_X(MatrixDenseView_new<T> * X_)
{
    if(X != nullptr) eslog::error("matrix X is already set\n");

    X = X_;
}



template<typename T, typename I>
void trsm_trirhs_chunk_splitfactor<T,I>::set_X_rowtrails(VectorDenseView_new<I> * X_rowtrails_)
{
    if(X_rowtrails != nullptr) eslog::error("matrix X_rowtrails is already set\n");

    X_rowtrails = X_rowtrails_;
}



template<typename T, typename I>
void trsm_trirhs_chunk_splitfactor<T,I>::preprocess()
{
    stacktimer::push("trsm_trirhs_chunk_splitfactor::preprocess");

    if(preprocess_called) eslog::error("preprocess was already called\n");
    if(!set_config_called) eslog::error("config is not set\n");
    if(!set_range_called) eslog::error("range is not set\n");
    if(L == nullptr) eslog::error("matrix L is not set\n");
    if(X == nullptr) eslog::error("matrix X is not set\n");
    if(X_rowtrails == nullptr) eslog::error("X rowtrails is not set\n");
    if(!L->ator->is_data_accessible_cpu()) eslog::error("matrix L must be cpu-accessible\n");
    if(!X->ator->is_data_accessible_cpu()) eslog::error("matrix X must be cpu-accessible\n");
    if(!X_rowtrails->ator->is_data_accessible_cpu()) eslog::error("vector X_rowtrails must be cpu-accessible\n");

    size_t rhs_start = 0;
    size_t rhs_end = X_rowtrails->vals[k_end - 1] + 1;
    size_t rhs_size = rhs_end - rhs_start;

    prune_rows = (cfg.gemm_factor_prune == 'A' || cfg.gemm_factor_prune == 'R');
    prune_cols = (cfg.gemm_factor_prune == 'A' || cfg.gemm_factor_prune == 'C');

    sub_X_top.set_view(k_size, rhs_size, X->ld, X->order, nullptr, AllocatorCPU_new::get_singleton());
    op_submatrix_X_top.set_matrix_src(X);
    op_submatrix_X_top.set_matrix_dst(&sub_X_top);
    op_submatrix_X_top.set_bounds(k_start, k_end, rhs_start, rhs_end);

    sub_X_bot.set_view(X->nrows - k_end, rhs_size, X->ld, X->order, nullptr, AllocatorCPU_new::get_singleton());
    op_submatrix_X_bot.set_matrix_src(X);
    op_submatrix_X_bot.set_matrix_dst(&sub_X_bot);
    op_submatrix_X_bot.set_bounds(k_end, X->nrows, rhs_start, rhs_end);

    if(cfg.trsm_factor_spdn == 'S') {
        op_submatrix_L_top_sp.set_matrix_src(L);
        op_submatrix_L_top_sp.set_matrix_dst(&sub_L_top_sp);
        op_submatrix_L_top_sp.set_dst_order(cfg.trsm_factor_order);
        op_submatrix_L_top_sp.set_bounds(k_start, k_end, k_start, k_end);
        op_submatrix_L_top_sp.preprocess();
        size_t nnz = op_submatrix_L_top_sp.get_dst_nnz();

        sub_L_top_sp.set(k_size, k_size, nnz, cfg.trsm_factor_order, AllocatorCPU_new::get_singleton());
        sub_L_top_sp.prop.diag = L->prop.diag;
        sub_L_top_sp.prop.uplo = L->prop.uplo;

        op_trsm_sp.set_system_matrix(&sub_L_top_sp);
        op_trsm_sp.set_rhs_matrix(&sub_X_top);
        op_trsm_sp.set_solution_matrix(&sub_X_top);
    }
    if(cfg.trsm_factor_spdn == 'D') {
        op_submatrix_L_top_dn.set_matrix_src(L);
        op_submatrix_L_top_dn.set_matrix_dst(&sub_L_top_dn);
        op_submatrix_L_top_dn.set_bounds(k_start, k_end, k_start, k_end);
        op_submatrix_L_top_dn.preprocess();

        sub_L_top_dn.set(k_size, k_size, cfg.trsm_factor_order, AllocatorCPU_new::get_singleton());
        sub_L_top_dn.prop.diag = L->prop.diag;
        sub_L_top_dn.prop.uplo = L->prop.uplo;

        op_trsm_dn.set_system_matrix(&sub_L_top_dn);
        op_trsm_dn.set_rhs_sol(&sub_X_top);
    }

    if(sub_X_bot.nrows > 0) {
        if(cfg.gemm_factor_spdn == 'S') {
            op_sub_L_bot_sp = std::make_unique<submatrix_csx_csy_prune<T,I>>();
            op_sub_L_bot_sp->set_matrix_src(L);
            op_sub_L_bot_sp->set_dst_order(cfg.gemm_factor_order);
            op_sub_L_bot_sp->set_matrix_dst(&sub_L_bot_sp);
            op_sub_L_bot_sp->set_bounds(k_end, L->nrows, k_start, k_end);
            op_sub_L_bot_sp->set_pruning(prune_rows, prune_cols);
            op_sub_L_bot_sp->preprocess();

            sub_L_bot_sp.set(op_sub_L_bot_sp->get_dst_nrows(), op_sub_L_bot_sp->get_dst_ncols(), op_sub_L_bot_sp->get_dst_nnz(), cfg.gemm_factor_order, AllocatorCPU_new::get_singleton());

            if(prune_rows) {
                sub_L_bot_nonempty_rows.set(op_sub_L_bot_sp->get_dst_nrows(), AllocatorCPU_new::get_singleton());
                sub_L_bot_nonempty_rows.alloc();
                op_sub_L_bot_sp->get_nonempty_rows(sub_L_bot_nonempty_rows);
            }
            if(prune_cols) {
                sub_L_bot_nonempty_cols.set(op_sub_L_bot_sp->get_dst_ncols(), AllocatorCPU_new::get_singleton());
                sub_L_bot_nonempty_cols.alloc();
                op_sub_L_bot_sp->get_nonempty_cols(sub_L_bot_nonempty_cols);
            }
        }
        if(cfg.gemm_factor_spdn == 'D') {
            op_sub_L_bot_dn = std::make_unique<submatrix_csx_dny_prune<T,I>>();
            op_sub_L_bot_dn->set_matrix_src(L);
            op_sub_L_bot_dn->set_matrix_dst(&sub_L_bot_dn);
            op_sub_L_bot_dn->set_bounds(k_end, L->nrows, k_start, k_end);
            op_sub_L_bot_dn->set_pruning(prune_rows, prune_cols);
            op_sub_L_bot_dn->preprocess();

            sub_L_bot_dn.set(op_sub_L_bot_dn->get_dst_nrows(), op_sub_L_bot_dn->get_dst_ncols(), cfg.gemm_factor_order, AllocatorCPU_new::get_singleton());

            if(prune_rows) {
                sub_L_bot_nonempty_rows.set(op_sub_L_bot_dn->get_dst_nrows(), AllocatorCPU_new::get_singleton());
                sub_L_bot_nonempty_rows.alloc();
                op_sub_L_bot_dn->get_nonempty_rows(sub_L_bot_nonempty_rows);
            }
            if(prune_cols) {
                sub_L_bot_nonempty_cols.set(op_sub_L_bot_dn->get_dst_ncols(), AllocatorCPU_new::get_singleton());
                sub_L_bot_nonempty_cols.alloc();
                op_sub_L_bot_dn->get_nonempty_cols(sub_L_bot_nonempty_cols);
            }
        }

        if(prune_cols) {
            sub_X_top_pruned.set(sub_L_bot_nonempty_cols.size, rhs_size, X->order, AllocatorCPU_new::get_singleton());

            op_prune_X_top.set_matrix_src(&sub_X_top);
            op_prune_X_top.set_matrix_dst(&sub_X_top_pruned);
            op_prune_X_top.set_row_map(&sub_L_bot_nonempty_cols);
            op_prune_X_top.set_col_map(nullptr);
        }
        if(prune_rows) {
            sub_X_bot_pruned.set(sub_L_bot_nonempty_rows.size, rhs_size, X->order, AllocatorCPU_new::get_singleton());

            op_prune_X_bot.set_matrix_src(&sub_X_bot);
            op_prune_X_bot.set_matrix_dst(&sub_X_bot_pruned);
            op_prune_X_bot.set_row_map(&sub_L_bot_nonempty_rows);
            op_prune_X_bot.set_col_map(nullptr);
        }

        MatrixDenseView_new<T> * sub_X_top_to_use_in_gemm = (prune_cols ? &sub_X_top_pruned : &sub_X_top);
        MatrixDenseView_new<T> * sub_X_bot_to_use_in_gemm = (prune_rows ? &sub_X_bot_pruned : &sub_X_bot);

        if(cfg.gemm_factor_spdn == 'S') {
            op_gemm_sp.set_matrix_A(&sub_L_bot_sp);
            op_gemm_sp.set_matrix_B(sub_X_top_to_use_in_gemm);
            op_gemm_sp.set_matrix_C(sub_X_bot_to_use_in_gemm);
            op_gemm_sp.set_coefficients(T{-1}, T{1});
        }
        if(cfg.gemm_factor_spdn == 'D') {
            op_gemm_dn.set_matrix_A(&sub_L_bot_dn);
            op_gemm_dn.set_matrix_B(sub_X_top_to_use_in_gemm);
            op_gemm_dn.set_matrix_C(sub_X_bot_to_use_in_gemm);
            op_gemm_dn.set_coefficients(T{-1}, T{1});
        }

        if(prune_rows) {
            op_deprune_X_bot.set_matrix_src(&sub_X_bot_pruned);
            op_deprune_X_bot.set_matrix_dst(&sub_X_bot);
            op_deprune_X_bot.set_row_map(&sub_L_bot_nonempty_rows);
            op_deprune_X_bot.set_col_map(nullptr);
            op_deprune_X_bot.set_mode(supermatrix_dnx_dnx_noncontig<T,I>::mode::assign);
        }

    }

    stacktimer::pop();

    preprocess_called = true;
}



template<typename T, typename I>
void trsm_trirhs_chunk_splitfactor<T,I>::perform()
{
    stacktimer::push("trsm_trirhs_chunk_splitfactor::perform");

    if(!preprocess_called) eslog::error("preprocess was not called\n");

    op_submatrix_X_top.perform();
    op_submatrix_X_bot.perform();

    if(cfg.trsm_factor_spdn == 'S') {
        sub_L_top_sp.alloc();
        op_submatrix_L_top_sp.perform();
        op_trsm_sp.perform();
        sub_L_top_sp.free();
    }
    if(cfg.trsm_factor_spdn == 'D') {
        sub_L_top_dn.alloc();
        op_submatrix_L_top_dn.perform_all();
        op_trsm_dn.perform();
        sub_L_top_dn.free();
    }

    if(sub_X_bot.nrows > 0) {
        // alloc tmp matrices
        if(cfg.gemm_factor_spdn == 'S') sub_L_bot_sp.alloc();
        if(cfg.gemm_factor_spdn == 'D') sub_L_bot_dn.alloc();
        if(prune_cols) sub_X_top_pruned.alloc();
        if(prune_rows) sub_X_bot_pruned.alloc();
        
        // extract submatrices
        if(cfg.gemm_factor_spdn == 'S') op_sub_L_bot_sp->perform();
        if(cfg.gemm_factor_spdn == 'D') op_sub_L_bot_dn->perform();
        if(prune_cols) op_prune_X_top.perform();
        if(prune_rows) op_prune_X_bot.perform();

        // peform the GEMM
        if(cfg.gemm_factor_spdn == 'S') op_gemm_sp.perform();
        if(cfg.gemm_factor_spdn == 'D') op_gemm_dn.perform();

        // return X_bot submatrix back
        if(prune_rows) op_deprune_X_bot.perform();

        // free tmp matrices
        if(cfg.gemm_factor_spdn == 'S') sub_L_bot_sp.free();
        if(cfg.gemm_factor_spdn == 'D') sub_L_bot_dn.free();
        if(prune_cols) sub_X_top_pruned.free();
        if(prune_rows) sub_X_bot_pruned.free();
    }

    stacktimer::pop();
}



#define INSTANTIATE_T_I(T,I) \
template class trsm_trirhs_chunk_splitfactor<T,I>;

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
