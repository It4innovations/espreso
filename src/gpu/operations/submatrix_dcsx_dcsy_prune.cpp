
#include "gpu/operations/submatrix_dcsx_dcsy_prune.h"

#include "basis/utilities/stacktimer.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
void submatrix_dcsx_dcsy_prune<T,I>::set_bounds(size_t row_start_, size_t row_end_, size_t col_start_, size_t col_end_)
{
    if(called_set_bounds) eslog::error("bounds are already set\n");

    row_start = row_start_;
    row_end = row_end_;
    col_start = col_start_;
    col_end = col_end_;

    called_set_bounds = true;
}



template<typename T, typename I>
void submatrix_dcsx_dcsy_prune<T,I>::set_matrix_src(MatrixCsxView_new<T,I> * M_src_)
{
    if(M_src != nullptr) eslog::error("source matrix is already set\n");
    if(M_src_ == nullptr) eslog::error("source matrix cannot be nullptr\n");

    M_src = M_src_;
}



template<typename T, typename I>
void submatrix_dcsx_dcsy_prune<T,I>::set_pruning(bool prune_rows_, bool prune_cols_)
{
    if(called_set_pruning) eslog::error("pruning is already set\n");

    prune_rows = prune_rows_;
    prune_cols = prune_cols_;

    called_set_pruning = true;
}



template<typename T, typename I>
void submatrix_dcsx_dcsy_prune<T,I>::set_matrix_dst_order(char dst_order_)
{
    if(dst_order != '_') eslog::error("dst matrix order is already set\n");

    dst_order = dst_order_;
}



template<typename T, typename I>
void submatrix_dcsx_dcsy_prune<T,I>::preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess)
{
    stacktimer::push("submatrix_dcsx_dcsy_prune::preprocess_submit");

    if(!called_set_bounds) eslog::error("bounds are not set\n");
    if(!called_set_pruning) eslog::error("pruning is not set\n");
    if(called_preprocess) eslog::error("preprocess has already been called\n");
    if(dst_order == '_') eslog::error("dst matrix order is not set\n");
    if(M_src == nullptr) eslog::error("source matrix is not set\n");
    if(!M_src->ator->is_data_accessible_gpu()) eslog::error("source matrix must be gpu-accessible\n");
    if(row_start > row_end || row_end > M_src->nrows || col_start > col_end || col_end > M_src->ncols) eslog::error("wrong bounds\n");

    if(M_src->order == dst_order) {
        op_sub_prune = submatrix_dcsx_dcsx_prune<T,I>::make();
        op_sub_prune->set_bounds(row_start, row_end, col_start, col_end);
        op_sub_prune->set_matrix_src(M_src);
        op_sub_prune->set_pruning(prune_rows, prune_cols);
        op_sub_prune->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
        wss_tmp_perform_overlap = std::max(wss_tmp_perform_overlap, op_sub_prune->get_wss_tmp_perform());
        wss_tmp_perform_linear = 0;
    } else {
        ator_tmp_wrapper.set_wrapper(ator_tmp_preprocess);

        op_sub_prune = submatrix_dcsx_dcsx_prune<T,I>::make();
        op_sub_prune->set_bounds(row_start, row_end, col_start, col_end);
        op_sub_prune->set_matrix_src(M_src);
        op_sub_prune->set_pruning(prune_rows, prune_cols);
        op_sub_prune->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
        wss_tmp_perform_overlap = std::max(wss_tmp_perform_overlap, op_sub_prune->get_wss_tmp_perform());

        M_sub_pruned.set(op_sub_prune->get_dst_nrows(), op_sub_prune->get_dst_ncols(), op_sub_prune->get_dst_nnz(), M_src->order, &ator_tmp_wrapper);
        wss_tmp_perform_linear += M_sub_pruned.get_memory_impact();
        M_sub_pruned.alloc();

        op_sub_prune->set_matrix_dst(&M_sub_pruned);
        AllocatorSinglePointer_new::alloc_from_with_scope(ator_tmp_preprocess, op_sub_prune->get_wss_tmp_perform(), [&](AllocatorSinglePointer_new & ator){
            op_sub_prune->perform_submit(q, &ator);
        });

        op_convert = convert_dcsx_dcsy<T,I>::make();
        op_convert->set_matrix_src(&M_sub_pruned);
        op_convert->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
        wss_tmp_perform_overlap = std::max(wss_tmp_perform_overlap, op_convert->get_wss_tmp_perform());

        M_sub_pruned.free();

        ator_tmp_wrapper.unset_wrapper();
    }

    wss_tmp_perform = wss_tmp_perform_linear + wss_tmp_perform_overlap;

    called_preprocess = true;

    stacktimer::pop();
}



template<typename T, typename I>
size_t submatrix_dcsx_dcsy_prune<T,I>::get_dst_nrows()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return op_sub_prune->get_dst_nrows();
}



template<typename T, typename I>
size_t submatrix_dcsx_dcsy_prune<T,I>::get_dst_ncols()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return op_sub_prune->get_dst_ncols();
}



template<typename T, typename I>
size_t submatrix_dcsx_dcsy_prune<T,I>::get_dst_nnz()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return op_sub_prune->get_dst_nnz();
}



template<typename T, typename I>
size_t submatrix_dcsx_dcsy_prune<T,I>::get_wss_tmp_perform()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return wss_tmp_perform;
}



template<typename T, typename I>
VectorDenseView_new<I> submatrix_dcsx_dcsy_prune<T,I>::get_nonempty_rows()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");
    if(!prune_rows) eslog::error("rows are not pruned\n");

    return op_sub_prune->get_nonempty_rows();
}



template<typename T, typename I>
VectorDenseView_new<I> submatrix_dcsx_dcsy_prune<T,I>::get_nonempty_cols()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");
    if(!prune_cols) eslog::error("cols are not pruned\n");

    return op_sub_prune->get_nonempty_cols();
}



template<typename T, typename I>
void submatrix_dcsx_dcsy_prune<T,I>::set_matrix_dst(MatrixCsxView_new<T,I> * M_dst_)
{
    if(M_dst != nullptr) eslog::error("destination matrix is already set\n");
    if(M_dst_ == nullptr) eslog::error("destination matrix cannot be nullptr\n");

    M_dst = M_dst_;
}



template<typename T, typename I>
void submatrix_dcsx_dcsy_prune<T,I>::perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    stacktimer::push("submatrix_dcsx_dcsy_prune::perform_submit");

    if(!called_preprocess) eslog::error("preprocess has not been called\n");
    if(ator_tmp_perform->get_capacity() < wss_tmp_perform) eslog::error("insufficient tmp allocator capacity\n");
    if(M_dst == nullptr) eslog::error("destination matrix is not set\n");
    if(!M_dst->ator->is_data_accessible_gpu()) eslog::error("destination matrix must be gpu-accessible\n");
    if(M_dst->nrows != op_sub_prune->get_dst_nrows() || M_dst->ncols != op_sub_prune->get_dst_ncols()) eslog::error("wrong output matrix size\n");
    if(M_dst->nnz != op_sub_prune->get_dst_nnz()) eslog::error("wrong output matrix nnz\n");
    if(M_dst->order != dst_order) eslog::error("destination matrix order does not match the previously provided\n");

    if(!called_perform) {
        if(M_src->order == dst_order) {
            op_sub_prune->set_matrix_dst(M_dst);
        } else {
            op_convert->set_matrix_dst(M_dst);
        }

        called_perform = true;
    }

    if(M_src->order == dst_order) {
        op_sub_prune->perform_submit(q, ator_tmp_perform);
    } else {
        allocators_tmp_perform_scope(ator_tmp_perform, wss_tmp_perform_linear, wss_tmp_perform_overlap,
          [&](AllocatorArena_new & ator_tmp_perform_linear, AllocatorSinglePointer_new & ator_tmp_perform_overlap){
            ator_tmp_wrapper.set_wrapper(&ator_tmp_perform_linear);

            M_sub_pruned.alloc();
            op_sub_prune->perform_submit(q, &ator_tmp_perform_overlap);
            op_convert->perform_submit(q, &ator_tmp_perform_overlap);
            M_sub_pruned.free();

            ator_tmp_wrapper.unset_wrapper();
        });
    }

    stacktimer::pop();
}



#define INSTANTIATE_T_I(T,I) \
template class submatrix_dcsx_dcsy_prune<T,I>;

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
