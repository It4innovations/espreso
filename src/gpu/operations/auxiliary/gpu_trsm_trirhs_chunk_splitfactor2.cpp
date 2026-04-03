
#include "gpu/operations/auxiliary/gpu_trsm_trirhs_chunk_splitfactor2.h"

#include "basis/utilities/stacktimer.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
void gpu_trsm_trirhs_chunk_splitfactor2<T,I>::set_config(config cfg_)
{
    if(called_set_config) eslog::error("config has already been set\n");

    cfg = cfg_;

    called_set_config = true;
}



template<typename T, typename I>
void gpu_trsm_trirhs_chunk_splitfactor2<T,I>::set_range(size_t k_start_, size_t k_end_)
{
    if(called_set_range) eslog::error("range has already been set\n");

    k_start = k_start_;
    k_end = k_end_;
    k_size = k_end - k_start;

    called_set_range = true;
}



template<typename T, typename I>
void gpu_trsm_trirhs_chunk_splitfactor2<T,I>::set_handles(gpu::spblas::handle handle_spblas_, gpu::dnblas::handle handle_dnblas_)
{
    if(called_set_handles) eslog::error("handles have already been set\n");

    handle_spblas = handle_spblas_;
    handle_dnblas = handle_dnblas_;

    called_set_handles = true;
}



template<typename T, typename I>
void gpu_trsm_trirhs_chunk_splitfactor2<T,I>::set_matrix_d_L(MatrixCsxView_new<T,I> * d_L_)
{
    if(d_L != nullptr) eslog::error("matrix d_L is already set\n");
    if(d_L_ == nullptr) eslog::error("d_L cannot be nullptr\n");

    d_L = d_L_;
}



template<typename T, typename I>
void gpu_trsm_trirhs_chunk_splitfactor2<T,I>::set_matrix_d_X(MatrixDenseView_new<T> * d_X_)
{
    if(d_X != nullptr) eslog::error("matrix d_X is already set\n");
    if(d_X_ == nullptr) eslog::error("d_X cannot be nullptr\n");

    d_X = d_X_;
}



template<typename T, typename I>
void gpu_trsm_trirhs_chunk_splitfactor2<T,I>::set_h_X_rowtrails(VectorDenseView_new<I> * h_X_rowtrails_)
{
    if(h_X_rowtrails != nullptr) eslog::error("X rowtrails are already set\n");
    if(h_X_rowtrails_ == nullptr) eslog::error("X rowtrails cannot be nullptr\n");

    h_X_rowtrails = h_X_rowtrails_;
}



template<typename T, typename I>
void gpu_trsm_trirhs_chunk_splitfactor2<T,I>::preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess)
{
    stacktimer::push("gpu_trsm_trirhs_chunk_splitfactor2::preprocess_submit");

    if(!called_set_config) eslog::error("config is not set\n");
    if(!called_set_range) eslog::error("range is not set\n");
    if(!called_set_handles) eslog::error("handles are not set\n");
    if(called_preprocess) eslog::error("preprocess has already been called\n");
    if(d_L == nullptr) eslog::error("matrix L is not set\n");
    if(d_X == nullptr) eslog::error("matrix X is not set\n");
    if(h_X_rowtrails == nullptr) eslog::error("X rowtrails are not set\n");
    if(d_L->nrows != d_L->ncols) eslog::error("L is not square\n");
    if(d_L->nrows != d_X->nrows) eslog::error("incompatible matrices\n");
    if(h_X_rowtrails->size != d_X->nrows) eslog::error("wrong X rowtrails size\n");
    if(d_L->prop.uplo != 'L') eslog::error("matrix L must have uplo=L\n");

    rhs_end = h_X_rowtrails->vals[k_end - 1] + 1;

    ator_tmp_wrapper.set_wrapper(ator_tmp_preprocess);

    d_sub_X_top.set_view(k_size, rhs_end, d_X->ld, d_X->order, nullptr, d_X->ator);
    op_submatrix_d_X_top.set_matrix_src(d_X);
    op_submatrix_d_X_top.set_matrix_dst(&d_sub_X_top);
    op_submatrix_d_X_top.set_bounds(k_start, k_end, 0, rhs_end);

    d_sub_X_bot.set_view(d_X->nrows - k_end, rhs_end, d_X->ld, d_X->order, nullptr, d_X->ator);
    op_submatrix_d_X_bot.set_matrix_src(d_X);
    op_submatrix_d_X_bot.set_matrix_dst(&d_sub_X_bot);
    op_submatrix_d_X_bot.set_bounds(k_end, d_X->nrows, 0, rhs_end);

    {
        if(cfg.trsm_factor_spdn == 'S') {
            op_d_submatrix_L_top_sp = std::make_unique<submatrix_dcsx_dcsy<T,I>>();
            op_d_submatrix_L_top_sp->set_bounds(k_start, k_end, k_start, k_end);
            op_d_submatrix_L_top_sp->set_matrix_src(d_L);
            op_d_submatrix_L_top_sp->set_matrix_dst_order(cfg.trsm_factor_order);
            op_d_submatrix_L_top_sp->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
            wss_tmp_perform_top_overlap = std::max(wss_tmp_perform_top_overlap, op_d_submatrix_L_top_sp->get_wss_tmp_perform());

            d_sub_L_top_sp.set(k_size, k_size, op_d_submatrix_L_top_sp->get_dst_nnz(), cfg.trsm_factor_order, &ator_tmp_wrapper);
            d_sub_L_top_sp.prop.uplo = d_L->prop.uplo;
            wss_tmp_perform_top_linear += d_sub_L_top_sp.get_memory_impact();
            d_sub_L_top_sp.alloc();

            op_d_submatrix_L_top_sp->set_matrix_dst(&d_sub_L_top_sp);
            AllocatorSinglePointer_new::alloc_from_with_scope(ator_tmp_preprocess, op_d_submatrix_L_top_sp->get_wss_tmp_perform(), [&](AllocatorSinglePointer_new & ator){
                op_d_submatrix_L_top_sp->perform_submit(q, &ator);
            });

            op_d_trsm_sp = trsm_dcsx_ddny_ddny<T,I>::make();
            op_d_trsm_sp->set_handles(handle_spblas);
            op_d_trsm_sp->set_matrix_A(&d_sub_L_top_sp);
            op_d_trsm_sp->set_matrix_B(&d_sub_X_top);
            op_d_trsm_sp->set_matrix_X(&d_sub_X_top);
            op_d_trsm_sp->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
            wss_tmp_perform_top_overlap = std::max(wss_tmp_perform_top_overlap, op_d_trsm_sp->get_wss_tmp_perform());

            d_sub_L_top_sp.free();
        }
        if(cfg.trsm_factor_spdn == 'D') {
            d_sub_L_top_dn.set(k_size, k_size, cfg.trsm_factor_order, &ator_tmp_wrapper);
            d_sub_L_top_dn.prop.uplo = d_L->prop.uplo;
            wss_tmp_perform_top_linear += d_sub_L_top_dn.get_memory_impact();

            op_d_submatrix_L_top_dn = submatrix_dcsx_ddny<T,I>::make();
            op_d_submatrix_L_top_dn->set_bounds(k_start, k_end, k_start, k_end);
            op_d_submatrix_L_top_dn->set_matrix_src(d_L);
            op_d_submatrix_L_top_dn->set_matrix_dst(&d_sub_L_top_dn);
            op_d_submatrix_L_top_dn->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
            wss_tmp_perform_top_overlap = std::max(wss_tmp_perform_top_overlap, op_d_submatrix_L_top_dn->get_wss_tmp_perform());

            op_d_trsm_dn = trsm_ddnx_ddny<T>::make();
            op_d_trsm_dn->set_handles(handle_dnblas);
            op_d_trsm_dn->set_matrix_A(&d_sub_L_top_dn);
            op_d_trsm_dn->set_matrix_X(&d_sub_X_top);
            op_d_trsm_dn->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
            wss_tmp_perform_top_overlap = std::max(wss_tmp_perform_top_overlap, op_d_trsm_dn->get_wss_tmp_perform());
        }
    }

    gemm_prune_rows = (cfg.gemm_factor_prune == 'R') || (cfg.gemm_factor_prune == 'A');
    gemm_prune_cols = (cfg.gemm_factor_prune == 'C') || (cfg.gemm_factor_prune == 'A');

    if(d_sub_X_bot.nrows > 0) {
        if(cfg.gemm_factor_spdn == 'S') {
            op_d_submatrix_L_bot_sp = std::make_unique<submatrix_dcsx_dcsy_prune<T,I>>();
            op_d_submatrix_L_bot_sp->set_bounds(k_end, d_L->nrows, k_start, k_end);
            op_d_submatrix_L_bot_sp->set_matrix_src(d_L);
            op_d_submatrix_L_bot_sp->set_matrix_dst(&d_sub_L_bot_sp);
            op_d_submatrix_L_bot_sp->set_pruning(gemm_prune_rows, gemm_prune_cols);
            op_d_submatrix_L_bot_sp->set_matrix_dst_order(cfg.gemm_factor_order);
            op_d_submatrix_L_bot_sp->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
            wss_tmp_perform_bot_overlap = std::max(wss_tmp_perform_bot_overlap, op_d_submatrix_L_bot_sp->get_wss_tmp_perform());
            if(gemm_prune_rows) d_sub_L_bot_nonempty_rows = op_d_submatrix_L_bot_sp->get_nonempty_rows();
            if(gemm_prune_cols) d_sub_L_bot_nonempty_cols = op_d_submatrix_L_bot_sp->get_nonempty_cols();

            d_sub_L_bot_sp.set(op_d_submatrix_L_bot_sp->get_dst_nrows(), op_d_submatrix_L_bot_sp->get_dst_ncols(), op_d_submatrix_L_bot_sp->get_dst_nnz(), cfg.gemm_factor_order, &ator_tmp_wrapper);
            wss_tmp_perform_bot_linear += d_sub_L_bot_sp.get_memory_impact();
        }
        if(cfg.gemm_factor_spdn == 'D') {
            op_d_submatrix_L_bot_dn = submatrix_dcsx_ddny_prune<T,I>::make();
            op_d_submatrix_L_bot_dn->set_bounds(k_end, d_L->nrows, k_start, k_end);
            op_d_submatrix_L_bot_dn->set_matrix_src(d_L);
            op_d_submatrix_L_bot_dn->set_matrix_dst(&d_sub_L_bot_dn);
            op_d_submatrix_L_bot_dn->set_pruning(gemm_prune_rows, gemm_prune_cols);
            op_d_submatrix_L_bot_dn->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
            wss_tmp_perform_bot_overlap = std::max(wss_tmp_perform_bot_overlap, op_d_submatrix_L_bot_dn->get_wss_tmp_perform());
            if(gemm_prune_rows) d_sub_L_bot_nonempty_rows = op_d_submatrix_L_bot_dn->get_nonempty_rows();
            if(gemm_prune_cols) d_sub_L_bot_nonempty_cols = op_d_submatrix_L_bot_dn->get_nonempty_cols();

            d_sub_L_bot_dn.set(op_d_submatrix_L_bot_dn->get_dst_nrows(), op_d_submatrix_L_bot_dn->get_dst_ncols(), cfg.gemm_factor_order, &ator_tmp_wrapper);
            wss_tmp_perform_bot_linear += d_sub_L_bot_dn.get_memory_impact();
        }

        if(gemm_prune_rows) {
            d_sub_X_bot_pruned.set(d_sub_L_bot_nonempty_rows.size, d_sub_X_bot.ncols, d_sub_X_bot.order, &ator_tmp_wrapper);
            wss_tmp_perform_bot_linear += d_sub_X_bot_pruned.get_memory_impact();

            op_d_deprune_X_bot = supermatrix_ddnx_ddnx_noncontig<T,I>::make();
            op_d_deprune_X_bot->set_matrix_src(&d_sub_X_bot_pruned);
            op_d_deprune_X_bot->set_matrix_dst(&d_sub_X_bot);
            op_d_deprune_X_bot->set_row_map(&d_sub_L_bot_nonempty_rows);
            op_d_deprune_X_bot->set_mode(supermatrix_ddnx_ddnx_noncontig<T,I>::mode::accumulate);
        }
        if(gemm_prune_cols) {
            d_sub_X_top_pruned.set(d_sub_L_bot_nonempty_cols.size, d_sub_X_top.ncols, d_sub_X_top.order, &ator_tmp_wrapper);
            wss_tmp_perform_bot_linear += d_sub_X_top_pruned.get_memory_impact();

            op_d_prune_X_top = submatrix_ddnx_ddnx_noncontig<T,I>::make();
            op_d_prune_X_top->set_matrix_src(&d_sub_X_top);
            op_d_prune_X_top->set_matrix_dst(&d_sub_X_top_pruned);
            op_d_prune_X_top->set_row_map(&d_sub_L_bot_nonempty_cols);
        }

        if(cfg.gemm_factor_spdn == 'S') {
            d_sub_L_bot_sp.alloc();
            AllocatorSinglePointer_new::alloc_from_with_scope(ator_tmp_preprocess, op_d_submatrix_L_bot_sp->get_wss_tmp_perform(), [&](AllocatorSinglePointer_new & ator_tmp){
                op_d_submatrix_L_bot_sp->perform_submit(q, &ator_tmp);
            });

            op_d_gemm_sp = gemm_dcsx_ddny_ddnz<T,I>::make();
            op_d_gemm_sp->set_handles(handle_spblas);
            op_d_gemm_sp->set_matrix_A(&d_sub_L_bot_sp);
            op_d_gemm_sp->set_matrix_B(gemm_prune_cols ? &d_sub_X_top_pruned : &d_sub_X_top);
            op_d_gemm_sp->set_matrix_C(gemm_prune_rows ? &d_sub_X_bot_pruned : &d_sub_X_bot);
            op_d_gemm_sp->set_coefficients(T{-1}, (gemm_prune_rows ? T{0} : T{1}));
            op_d_gemm_sp->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
            wss_tmp_perform_bot_overlap = std::max(wss_tmp_perform_bot_overlap, op_d_gemm_sp->get_wss_tmp_perform());

            d_sub_L_bot_sp.free();
        }
        if(cfg.gemm_factor_spdn == 'D') {
            op_d_gemm_dn = gemm_ddnx_ddny_ddnz<T>::make();
            op_d_gemm_dn->set_handles(handle_dnblas);
            op_d_gemm_dn->set_matrix_A(&d_sub_L_bot_dn);
            op_d_gemm_dn->set_matrix_B(gemm_prune_cols ? &d_sub_X_top_pruned : &d_sub_X_top);
            op_d_gemm_dn->set_matrix_C(gemm_prune_rows ? &d_sub_X_bot_pruned : &d_sub_X_bot);
            op_d_gemm_dn->set_coefficients(T{-1}, (gemm_prune_rows ? T{0} : T{1}));
            op_d_gemm_dn->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
            wss_tmp_perform_bot_overlap = std::max(wss_tmp_perform_bot_overlap, op_d_gemm_dn->get_wss_tmp_perform());
        }
    }

    ator_tmp_wrapper.unset_wrapper();

    wss_tmp_perform_top = wss_tmp_perform_top_linear + wss_tmp_perform_top_overlap;
    wss_tmp_perform_bot = wss_tmp_perform_bot_linear + wss_tmp_perform_bot_overlap;
    wss_tmp_perform = std::max(wss_tmp_perform_top, wss_tmp_perform_bot);

    called_preprocess = true;

    stacktimer::pop();
}



template<typename T, typename I>
size_t gpu_trsm_trirhs_chunk_splitfactor2<T,I>::get_wss_tmp_perform()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return wss_tmp_perform;
}



template<typename T, typename I>
void gpu_trsm_trirhs_chunk_splitfactor2<T,I>::perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    stacktimer::push("gpu_trsm_trirhs_chunk_splitfactor2::perform_submit");

    if(!called_preprocess) eslog::error("preprocess has not been called\n");
    if(ator_tmp_perform->get_capacity() < wss_tmp_perform) eslog::error("insufficient tmp allocator capacity\n");

    op_submatrix_d_X_top.perform();
    op_submatrix_d_X_bot.perform();

    allocators_tmp_perform_scope(ator_tmp_perform, wss_tmp_perform_top_linear, wss_tmp_perform_top_overlap,
      [&](AllocatorArena_new & ator_tmp_perform_linear, AllocatorSinglePointer_new & ator_tmp_perform_overlap){
        ator_tmp_wrapper.set_wrapper(&ator_tmp_perform_linear);

        if(cfg.trsm_factor_spdn == 'S') {
            d_sub_L_top_sp.alloc();

            op_d_submatrix_L_top_sp->perform_submit(q, &ator_tmp_perform_overlap);

            op_d_trsm_sp->perform_submit(q, &ator_tmp_perform_overlap);

            d_sub_L_top_sp.free();
        }
        if(cfg.trsm_factor_spdn == 'D') {
            d_sub_L_top_dn.alloc();

            op_d_submatrix_L_top_dn->perform_submit(q, &ator_tmp_perform_overlap);

            op_d_trsm_dn->perform_submit(q, &ator_tmp_perform_overlap);

            d_sub_L_top_dn.free();
        }

        ator_tmp_wrapper.unset_wrapper();
    });

    if(d_sub_X_bot.nrows > 0) {
        allocators_tmp_perform_scope(ator_tmp_perform, wss_tmp_perform_bot_linear, wss_tmp_perform_bot_overlap,
          [&](AllocatorArena_new & ator_tmp_perform_linear, AllocatorSinglePointer_new & ator_tmp_perform_overlap){
            ator_tmp_wrapper.set_wrapper(&ator_tmp_perform_linear);

            if(cfg.gemm_factor_spdn == 'S') d_sub_L_bot_sp.alloc();
            if(cfg.gemm_factor_spdn == 'D') d_sub_L_bot_dn.alloc();

            if(gemm_prune_cols) d_sub_X_top_pruned.alloc();
            if(gemm_prune_rows) d_sub_X_bot_pruned.alloc();

            if(cfg.gemm_factor_spdn == 'S') op_d_submatrix_L_bot_sp->perform_submit(q, &ator_tmp_perform_overlap);
            if(cfg.gemm_factor_spdn == 'D') op_d_submatrix_L_bot_dn->perform_submit(q, &ator_tmp_perform_overlap);

            if(gemm_prune_cols) op_d_prune_X_top->perform_submit(q);

            if(cfg.gemm_factor_spdn == 'S') op_d_gemm_sp->perform_submit(q, &ator_tmp_perform_overlap);
            if(cfg.gemm_factor_spdn == 'D') op_d_gemm_dn->perform_submit(q, &ator_tmp_perform_overlap);

            if(gemm_prune_rows) op_d_deprune_X_bot->perform_submit(q);

            if(gemm_prune_cols) d_sub_X_top_pruned.free();
            if(gemm_prune_rows) d_sub_X_bot_pruned.free();

            if(cfg.gemm_factor_spdn == 'S') d_sub_L_bot_sp.free();
            if(cfg.gemm_factor_spdn == 'D') d_sub_L_bot_dn.free();

            ator_tmp_wrapper.unset_wrapper();
        });
    }

    stacktimer::pop();
}



#define INSTANTIATE_T_I(T,I) \
template class gpu_trsm_trirhs_chunk_splitfactor2<T,I>;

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
