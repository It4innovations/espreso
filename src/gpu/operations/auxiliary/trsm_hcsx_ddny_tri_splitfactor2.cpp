
#include "gpu/operations/auxiliary/trsm_hcsx_ddny_tri_splitfactor2.h"

#include "basis/utilities/utils.h"
#include "basis/utilities/stacktimer.h"
#include "math/operations/pivots_trails_csx.h"
#include "math/operations/auxiliary/tri_partition_trsm.h"
#include "math/operations/submatrix_csx_csy.h"
#include "math/operations/pruning_subset_csx.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
void trsm_hcsx_ddny_tri_splitfactor2<T,I>::set_config(config cfg_)
{
    cfg = cfg_;

    called_set_config = true;
}



template<typename T, typename I>
void trsm_hcsx_ddny_tri_splitfactor2<T,I>::set_handles(gpu::spblas::handle spblas_handle_, gpu::dnblas::handle dnblas_handle_)
{
    if(called_set_handles) eslog::error("handles are already set\n");

    handle_spblas = spblas_handle_;
    handle_dnblas = dnblas_handle_;

    called_set_handles = true;
}



template<typename T, typename I>
void trsm_hcsx_ddny_tri_splitfactor2<T,I>::set_matrix_h_L(MatrixCsxView_new<T,I> * h_L_)
{
    if(h_L != nullptr) eslog::error("matrix h_L is already set\n");
    if(h_L_ == nullptr) eslog::error("h_L cannot be nullptr\n");

    h_L = h_L_;
}



template<typename T, typename I>
void trsm_hcsx_ddny_tri_splitfactor2<T,I>::set_matrix_d_X(MatrixDenseView_new<T> * d_X_)
{
    if(d_X != nullptr) eslog::error("matrix d_X is already set\n");
    if(d_X_ == nullptr) eslog::error("d_X cannot be nullptr\n");

    d_X = d_X_;
}



template<typename T, typename I>
void trsm_hcsx_ddny_tri_splitfactor2<T,I>::set_h_X_pattern(MatrixCsxView_new<T,I> * h_X_pattern_)
{
    if(h_X_pattern != nullptr) eslog::error("matrix h_X_pattern is already set\n");
    if(h_X_pattern_ == nullptr) eslog::error("h_X_pattern cannot be nullptr\n");

    h_X_pattern = h_X_pattern_;
}



template<typename T, typename I>
void trsm_hcsx_ddny_tri_splitfactor2<T,I>::preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess)
{
    stacktimer::push("trsm_hcsx_ddny_tri_splitfactor2::preprocess_submit");

    if(!called_set_handles) eslog::error("handles are not set\n");
    if(called_preprocess) eslog::error("preprocess has already been called\n");
    if(h_L == nullptr) eslog::error("matrix L is not set\n");
    if(d_X == nullptr) eslog::error("matrix X is not set\n");
    if(h_X_pattern == nullptr) eslog::error("X pattern is not set\n");
    if(h_L->nrows != h_L->ncols) eslog::error("matrix L is not square\n");
    if(h_L->nrows != d_X->nrows) eslog::error("incompatible matrices\n");
    if(h_L->prop.uplo != 'L') eslog::error("L has to have uplo=L\n");

    h_X_colpivots.set(h_X_pattern->ncols, AllocatorCPU_new::get_singleton());
    h_X_colpivots.alloc();
    math::operations::pivots_trails_csx<T,I>::do_all(h_X_pattern, &h_X_colpivots, 'C', 'P', 'B');

    h_X_rowtrails.set(h_X_pattern->nrows, AllocatorCPU_new::get_singleton());
    h_X_rowtrails.alloc();
    math::operations::pivots_trails_csx<T,I>::do_all(h_X_pattern, &h_X_rowtrails, 'R', 'T', 'F');

    for(size_t i = 1; i < h_X_colpivots.size; i++) {
        if(h_X_colpivots.vals[i-1] > h_X_colpivots.vals[i]) {
            eslog::error("X does not have lower triangular structure\n");
        }
    }
    for(size_t i = 1; i < h_X_rowtrails.size; i++) {
        if(h_X_rowtrails.vals[i-1] > h_X_rowtrails.vals[i]) {
            eslog::error("X does not have lower triangular structure\n");
        }
    }

    math::operations::tri_partition_trsm partitioner;
    partitioner.set_config(cfg.partition.algorithm, 'V', cfg.partition.parameter);
    partitioner.set_system(d_X->nrows, d_X->ncols);
    partitioner.set_output_partition(&partition);
    partitioner.setup();
    num_chunks = partitioner.get_num_chunks();
    partition.set(num_chunks + 1, AllocatorCPU_new::get_singleton());
    partition.alloc();
    partitioner.perform();

    ops_chunks.resize(num_chunks);

    ator_wrapper_L_origorder.set_wrapper(ator_tmp_preprocess);
    ator_wrapper_L_difforder.set_wrapper(ator_tmp_preprocess);

    d_L_origorder.set(h_L->nrows, h_L->ncols, h_L->nnz, h_L->order, &ator_wrapper_L_origorder);
    d_L_origorder.prop.uplo = h_L->prop.uplo;
    d_L_origorder.alloc();
    wss_tmp_factor = d_L_origorder.get_memory_impact();

    gpu::mgm::copy_submit(q, *h_L, d_L_origorder);

    if(h_L->order == cfg.gpu_factor_order) {
        d_L_to_use = &d_L_origorder;
    } else {
        d_L_difforder.set(h_L->nrows, h_L->ncols, h_L->nnz, change_order(h_L->order), &ator_wrapper_L_difforder);
        d_L_difforder.prop.uplo = h_L->prop.uplo;
        d_L_difforder.alloc();

        op_d_L_reorder = convert_dcsx_dcsy<T,I>::make();
        op_d_L_reorder->set_matrix_src(&d_L_origorder);
        op_d_L_reorder->set_matrix_dst(&d_L_difforder);
        op_d_L_reorder->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
        wss_tmp_reorder = op_d_L_reorder->get_wss_tmp_perform();
        AllocatorSinglePointer_new::alloc_from_with_scope(ator_tmp_preprocess, op_d_L_reorder->get_wss_tmp_perform(), [&](AllocatorSinglePointer_new & ator){
            op_d_L_reorder->perform_submit(q, &ator);
        });

        d_L_origorder.free();

        d_L_to_use = &d_L_difforder;
    }

    for(size_t ch = 0; ch < num_chunks; ch++) {
        stacktimer::info("trsm_hcsx_ddny_tri_splitfactor2::preprocess_submit chunk %zu", ch);

        size_t k_start = partition.vals[ch];
        size_t k_end = partition.vals[ch+1];

        typename gpu_trsm_trirhs_chunk_splitfactor2<T,I>::config op_config;
        op_config.trsm_factor_spdn = cfg.trsm_factor_spdn;
        op_config.trsm_factor_order = cfg.trsm_factor_order;
        op_config.gemm_factor_prune = cfg.gemm_factor_prune;
        
        if(cfg.gemm_spdn_criteria == 'S') {
            op_config.gemm_factor_spdn = 'S';
        }
        if(cfg.gemm_spdn_criteria == 'D') {
            op_config.gemm_factor_spdn = 'D';
        }
        if(cfg.gemm_spdn_criteria == 'C') {
            double fraction_treshold = cfg.gemm_spdn_param;
            double curr_fraction = ((double)ch + 0.5) / num_chunks;
            op_config.gemm_factor_spdn = ((curr_fraction < fraction_treshold) ? 'S' : 'D');
        }
        if(cfg.gemm_spdn_criteria == 'Z') {
            double fraction_treshold = cfg.gemm_spdn_param;
            double curr_fraction = (double)(k_start + k_end) / 2.0 / d_X->nrows;
            op_config.gemm_factor_spdn = ((curr_fraction < fraction_treshold) ? 'S' : 'D');
        }
        if(cfg.gemm_spdn_criteria == 'T') {
            math::operations::submatrix_csx_csy<T,I> op_sub_L_bot;
            op_sub_L_bot.set_matrix_src(h_L);
            op_sub_L_bot.set_dst_order('R');
            op_sub_L_bot.set_bounds(k_end, h_L->nrows, k_start, k_end);
            op_sub_L_bot.preprocess();
            size_t nnz = op_sub_L_bot.get_dst_nnz();
            if(cfg.gemm_factor_prune == 'N') {
                size_t nvals = (h_L->nrows - k_end) * (k_end - k_start);
                double fraction_treshold = cfg.gemm_spdn_param;
                double curr_fraction = (double)nnz / nvals;
                op_config.gemm_factor_spdn = ((curr_fraction < fraction_treshold) ? 'S' : 'D');
            }
            if(cfg.gemm_factor_prune != 'N') {
                MatrixCsxData_new<T,I> sub_L_bot_test;
                sub_L_bot_test.set(h_L->nrows - k_end, k_end - k_start, nnz, 'R', AllocatorCPU_new::get_singleton());
                sub_L_bot_test.alloc();
                op_sub_L_bot.set_matrix_dst(&sub_L_bot_test);
                op_sub_L_bot.perform();
                math::operations::pruning_subset_csx<T,I> op_pruning_subset;
                op_pruning_subset.set_matrix(&sub_L_bot_test);
                char pm = cfg.gemm_factor_prune;
                op_pruning_subset.set_pruning_mode(pm == 'R' || pm == 'A', pm == 'C' || pm == 'A');
                op_pruning_subset.setup();
                size_t nvals = op_pruning_subset.get_pruned_nrows() * op_pruning_subset.get_pruned_ncols();
                sub_L_bot_test.clear();
                double fraction_treshold = cfg.gemm_spdn_param;
                double curr_fraction = (double)nnz / nvals;
                op_config.gemm_factor_spdn = ((curr_fraction < fraction_treshold) ? 'S' : 'D');
            }
        }
        
        if(op_config.gemm_factor_spdn == 'S') {
            op_config.gemm_factor_order = cfg.gemm_factor_order_sp;
        }
        if(op_config.gemm_factor_spdn == 'D') {
            op_config.gemm_factor_order = cfg.gemm_factor_order_dn;
        }

        gpu_trsm_trirhs_chunk_splitfactor2<T,I> & op_chunk = ops_chunks[ch];
        op_chunk.set_config(op_config);
        op_chunk.set_range(k_start, k_end);
        op_chunk.set_handles(handle_spblas, handle_dnblas);
        op_chunk.set_matrix_d_L(d_L_to_use);
        op_chunk.set_matrix_d_X(d_X);
        op_chunk.set_h_X_rowtrails(&h_X_rowtrails);
        op_chunk.preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
        wss_tmp_chunks = std::max(wss_tmp_chunks, op_chunk.get_wss_tmp_perform());
    }

    d_L_to_use->free();

    ator_wrapper_L_origorder.unset_wrapper();
    ator_wrapper_L_difforder.unset_wrapper();

    wss_tmp_perform = wss_tmp_factor + std::max(wss_tmp_factor + wss_tmp_reorder, wss_tmp_chunks);

    called_preprocess = true;

    stacktimer::pop();
}



template<typename T, typename I>
size_t trsm_hcsx_ddny_tri_splitfactor2<T,I>::get_wss_tmp_perform()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return wss_tmp_perform;
}



template<typename T, typename I>
void trsm_hcsx_ddny_tri_splitfactor2<T,I>::perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    stacktimer::push("trsm_hcsx_ddny_tri_splitfactor2::perform_submit");

    if(!called_preprocess) eslog::error("preprocess has not been called\n");
    if(ator_tmp_perform->get_capacity() < wss_tmp_perform) eslog::error("insufficient tmp allocator capacity\n");

    void * ptr_tmp = ator_tmp_perform->get_pointer();
    void * ptr_tmp_factor_1 = ptr_tmp;
    void * ptr_tmp_chunks = utils::pointer_advance(ptr_tmp_factor_1, wss_tmp_factor);
    void * ptr_tmp_factor_2 = utils::pointer_advance(ptr_tmp_factor_1, wss_tmp_factor);
    void * ptr_tmp_reorder = utils::pointer_advance(ptr_tmp_factor_2, wss_tmp_factor);

    AllocatorArena_new ator_tmp_factor_1(ator_tmp_perform, ptr_tmp_factor_1, wss_tmp_factor);
    AllocatorSinglePointer_new ator_tmp_chunks(ator_tmp_perform, ptr_tmp_chunks, wss_tmp_chunks);
    AllocatorArena_new ator_tmp_factor_2(ator_tmp_perform, ptr_tmp_factor_2, wss_tmp_factor);
    AllocatorSinglePointer_new ator_tmp_reorder(ator_tmp_perform, ptr_tmp_reorder, wss_tmp_reorder);

    if(h_L->order == cfg.gpu_factor_order) {
        ator_wrapper_L_origorder.set_wrapper(&ator_tmp_factor_1);
        d_L_origorder.alloc();

        gpu::mgm::copy_submit(q, *h_L, d_L_origorder);
    } else {
        ator_wrapper_L_difforder.set_wrapper(&ator_tmp_factor_1);
        ator_wrapper_L_origorder.set_wrapper(&ator_tmp_factor_2);
        d_L_difforder.alloc();
        d_L_origorder.alloc();

        gpu::mgm::copy_submit(q, *h_L, d_L_origorder);

        op_d_L_reorder->perform_submit(q, &ator_tmp_reorder);

        d_L_origorder.free();
    }

    for(size_t ch = 0; ch < num_chunks; ch++) {
        stacktimer::info("trsm_hcsx_ddny_tri_splitfactor2::perform_submit chunk %zu", ch);

        gpu_trsm_trirhs_chunk_splitfactor2<T,I> & op_chunk = ops_chunks[ch];
        op_chunk.perform_submit(q, &ator_tmp_chunks);
    }

    d_L_to_use->free();

    if(h_L->order == cfg.gpu_factor_order) {
        ator_wrapper_L_origorder.unset_wrapper();
    } else {
        ator_wrapper_L_difforder.unset_wrapper();
        ator_wrapper_L_origorder.unset_wrapper();
    }

    stacktimer::pop();
}



#define INSTANTIATE_T_I(T,I) \
template class trsm_hcsx_ddny_tri_splitfactor2<T,I>;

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
