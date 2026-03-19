
#include "gpu/operations/auxiliary/gpu_trsm_trirhs_chunk_splitfactor.h"

#include "basis/utilities/stacktimer.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
void gpu_trsm_trirhs_chunk_splitfactor<T,I>::set_config(config cfg_)
{
    if(called_set_config) eslog::error("config has already been set\n");

    cfg = cfg_;

    called_set_config = true;
}



template<typename T, typename I>
void gpu_trsm_trirhs_chunk_splitfactor<T,I>::set_range(size_t k_start_, size_t k_end_)
{
    if(called_set_range) eslog::error("range has already been set\n");

    k_start = k_start_;
    k_end = k_end_;
    k_size = k_end - k_start;

    called_set_range = true;
}



template<typename T, typename I>
void gpu_trsm_trirhs_chunk_splitfactor<T,I>::set_handles(gpu::spblas::handle handle_spblas_, gpu::dnblas::handle handle_dnblas_)
{
    if(called_set_handles) eslog::error("handles have already been set\n");

    handle_spblas = handle_spblas_;
    handle_dnblas = handle_dnblas_;

    called_set_handles = true;
}



template<typename T, typename I>
void gpu_trsm_trirhs_chunk_splitfactor<T,I>::set_matrix_h_L(MatrixCsxView_new<T,I> * h_L_)
{
    if(h_L != nullptr) eslog::error("matrix h_L is already set\n");
    if(h_L_ == nullptr) eslog::error("h_L cannot be nullptr\n");

    h_L = h_L_;
}



template<typename T, typename I>
void gpu_trsm_trirhs_chunk_splitfactor<T,I>::set_matrix_d_X(MatrixDenseView_new<T> * d_X_)
{
    if(d_X != nullptr) eslog::error("matrix d_X is already set\n");
    if(d_X_ == nullptr) eslog::error("d_X cannot be nullptr\n");

    d_X = d_X_;
}



template<typename T, typename I>
void gpu_trsm_trirhs_chunk_splitfactor<T,I>::set_h_X_rowtrails(VectorDenseView_new<I> * h_X_rowtrails_)
{
    if(h_X_rowtrails != nullptr) eslog::error("X rowtrails are already set\n");
    if(h_X_rowtrails_ == nullptr) eslog::error("X rowtrails cannot be nullptr\n");

    h_X_rowtrails = h_X_rowtrails_;
}



template<typename T, typename I>
void gpu_trsm_trirhs_chunk_splitfactor<T,I>::preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess)
{
    stacktimer::push("gpu_trsm_trirhs_chunk_splitfactor::preprocess_submit");

    if(!called_set_config) eslog::error("config is not set\n");
    if(!called_set_range) eslog::error("range is not set\n");
    if(!called_set_handles) eslog::error("handles are not set\n");
    if(called_preprocess) eslog::error("preprocess has already been called\n");
    if(h_L == nullptr) eslog::error("matrix L is not set\n");
    if(d_X == nullptr) eslog::error("matrix X is not set\n");
    if(h_X_rowtrails == nullptr) eslog::error("X rowtrails are not set\n");
    if(h_L->nrows != h_L->ncols) eslog::error("L is not square\n");
    if(h_L->nrows != d_X->nrows) eslog::error("incompatible matrices\n");
    if(h_X_rowtrails->size != d_X->nrows) eslog::error("wrong X rowtrails size\n");
    if(h_L->prop.uplo != 'L') eslog::error("matrix L must have uplo=L\n");

    rhs_end = h_X_rowtrails->vals[k_end - 1] + 1;

    op_h_submatrix_L_top.set_matrix_src(h_L);
    op_h_submatrix_L_top.set_dst_order(cfg.trsm_factor_order);
    op_h_submatrix_L_top.set_matrix_dst(&h_sub_L_top_sp);
    op_h_submatrix_L_top.set_bounds(k_start, k_end, k_start, k_end);
    op_h_submatrix_L_top.preprocess();
    size_t nnz_L_top = op_h_submatrix_L_top.get_dst_nnz();
    h_sub_L_top_sp.set(k_size, k_size, nnz_L_top, cfg.trsm_factor_order, AllocatorHostPinned_new::get_singleton());
    h_sub_L_top_sp.prop.uplo = h_L->prop.uplo;
    h_sub_L_top_sp.prop.diag = h_L->prop.diag;
    h_sub_L_top_sp.alloc();
    op_h_submatrix_L_top.perform();

    op_h_submatrix_L_bot.set_matrix_src(h_L);
    op_h_submatrix_L_bot.set_dst_order(cfg.gemm_factor_order);
    op_h_submatrix_L_bot.set_matrix_dst(&h_sub_L_bot_sp);
    op_h_submatrix_L_bot.set_bounds(k_end, h_L->nrows, k_start, k_end);
    op_h_submatrix_L_bot.preprocess();
    size_t nnz_L_bot = op_h_submatrix_L_bot.get_dst_nnz();
    h_sub_L_bot_sp.set(h_L->nrows - k_end, k_size, nnz_L_bot, cfg.gemm_factor_order, AllocatorHostPinned_new::get_singleton());
    h_sub_L_bot_sp.alloc();
    op_h_submatrix_L_bot.perform();

    d_sub_X_top.set_view(k_size, rhs_end, d_X->ld, d_X->order, nullptr, AllocatorGPU_new::get_singleton());
    op_submatrix_d_X_top.set_matrix_src(d_X);
    op_submatrix_d_X_top.set_matrix_dst(&d_sub_X_top);
    op_submatrix_d_X_top.set_bounds(k_start, k_end, 0, rhs_end);

    d_sub_X_bot.set_view(d_X->nrows - k_end, rhs_end, d_X->ld, d_X->order, nullptr, AllocatorGPU_new::get_singleton());
    op_submatrix_d_X_bot.set_matrix_src(d_X);
    op_submatrix_d_X_bot.set_matrix_dst(&d_sub_X_bot);
    op_submatrix_d_X_bot.set_bounds(k_end, d_X->nrows, 0, rhs_end);

    op_trsm.set_config(cfg.trsm_factor_spdn);
    op_trsm.set_handles(handle_spblas, handle_dnblas);
    op_trsm.set_matrix_h_A(&h_sub_L_top_sp);
    op_trsm.set_matrix_d_X(&d_sub_X_top);
    op_trsm.set_matrix_d_B(&d_sub_X_top);
    op_trsm.preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
    wss_tmp_perform_overlap = std::max(wss_tmp_perform_overlap, op_trsm.get_wss_tmp_perform());

    if(d_sub_X_bot.nrows > 0) {
        bool prune_rows = ((cfg.gemm_factor_prune == 'R') || (cfg.gemm_factor_prune == 'A'));
        bool prune_cols = ((cfg.gemm_factor_prune == 'C') || (cfg.gemm_factor_prune == 'A'));
        op_gemm.set_config(cfg.gemm_factor_spdn, prune_rows, prune_cols);
        op_gemm.set_handles(handle_spblas, handle_dnblas);
        op_gemm.set_matrix_h_A(&h_sub_L_bot_sp);
        op_gemm.set_matrix_d_B(&d_sub_X_top);
        op_gemm.set_matrix_d_C(&d_sub_X_bot);
        op_gemm.set_coefficients(T{-1}, T{1});
        op_gemm.preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
        wss_tmp_perform_overlap = std::max(wss_tmp_perform_overlap, op_gemm.get_wss_tmp_perform());
    }

    wss_tmp_perform = wss_tmp_perform_overlap;

    called_preprocess = true;

    stacktimer::pop();
}



template<typename T, typename I>
size_t gpu_trsm_trirhs_chunk_splitfactor<T,I>::get_wss_tmp_perform()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return wss_tmp_perform;
}



template<typename T, typename I>
void gpu_trsm_trirhs_chunk_splitfactor<T,I>::perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    stacktimer::push("gpu_trsm_trirhs_chunk_splitfactor::perform_submit");

    if(!called_preprocess) eslog::error("preprocess has not been called\n");
    if(ator_tmp_perform->get_capacity() < wss_tmp_perform) eslog::error("insufficient tmp allocator capacity\n");

    op_h_submatrix_L_top.perform();

    op_h_submatrix_L_bot.perform();

    op_submatrix_d_X_top.perform();

    op_submatrix_d_X_bot.perform();

    op_trsm.perform_submit(q, ator_tmp_perform);

    if(d_sub_X_bot.nrows > 0) {
        op_gemm.perform_submit(q, ator_tmp_perform);
    }

    stacktimer::pop();
}



#define INSTANTIATE_T_I(T,I) \
template class gpu_trsm_trirhs_chunk_splitfactor<T,I>;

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
