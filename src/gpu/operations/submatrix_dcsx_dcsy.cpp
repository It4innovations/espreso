
#include "gpu/operations/submatrix_dcsx_dcsy.h"

#include "basis/utilities/stacktimer.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
void submatrix_dcsx_dcsy<T,I>::set_bounds(size_t row_start_, size_t row_end_, size_t col_start_, size_t col_end_)
{
    if(called_set_bounds) eslog::error("bounds are already set\n");

    row_start = row_start_;
    row_end = row_end_;
    col_start = col_start_;
    col_end = col_end_;

    called_set_bounds = true;
}



template<typename T, typename I>
void submatrix_dcsx_dcsy<T,I>::set_matrix_src(MatrixCsxView_new<T,I> * M_src_)
{
    if(M_src != nullptr) eslog::error("source matrix is already set\n");
    if(M_src_ == nullptr) eslog::error("source matrix cannot be nullptr\n");

    M_src = M_src_;
}



template<typename T, typename I>
void submatrix_dcsx_dcsy<T,I>::set_matrix_dst(MatrixCsxView_new<T,I> * M_dst_)
{
    if(M_dst != nullptr) eslog::error("destination matrix is already set\n");
    if(M_dst_ == nullptr) eslog::error("destination matrix cannot be nullptr\n");

    M_dst = M_dst_;
}



template<typename T, typename I>
void submatrix_dcsx_dcsy<T,I>::set_matrix_dst_order(char dst_order_)
{
    if(dst_order != '_') eslog::error("dst matrix order is already set\n");

    dst_order = dst_order_;
}



template<typename T, typename I>
void submatrix_dcsx_dcsy<T,I>::preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess)
{
    stacktimer::push("submatrix_dcsx_dcsy::preprocess_submit");

    if(!called_set_bounds) eslog::error("bounds are not set\n");
    if(called_preprocess) eslog::error("preprocess has already been called\n");
    if(dst_order == '_') eslog::error("dst matrix order is not set\n");
    if(M_src == nullptr) eslog::error("source matrix is not set\n");
    if(!M_src->ator->is_data_accessible_gpu()) eslog::error("source matrix must be gpu-accessible\n");
    if(row_start > row_end || row_end > M_src->nrows || col_start > col_end || col_end > M_src->ncols) eslog::error("wrong bounds\n");

    wss_tmp_perform = 0;

    if(M_src->order == dst_order) {
        op_sub = submatrix_dcsx_dcsx<T,I>::make();
        op_sub->set_bounds(row_start, row_end, col_start, col_end);
        op_sub->set_matrix_src(M_src);
        op_sub->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
        dst_nnz = op_sub->get_dst_nnz();
        wss_tmp_perform_overlap = std::max(wss_tmp_perform_overlap, op_sub->get_wss_tmp_perform());
    } else {
        ator_tmp_wrapper.set_wrapper(ator_tmp_preprocess);

        op_sub = submatrix_dcsx_dcsx<T,I>::make();
        op_sub->set_bounds(row_start, row_end, col_start, col_end);
        op_sub->set_matrix_src(M_src);
        op_sub->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
        dst_nnz = op_sub->get_dst_nnz();
        wss_tmp_perform_overlap = std::max(wss_tmp_perform_overlap, op_sub->get_wss_tmp_perform());

        M_sub.set(row_end - row_start, col_end - col_start, dst_nnz, M_src->order, &ator_tmp_wrapper);
        wss_tmp_perform_linear += M_sub.get_memory_impact();
        M_sub.alloc();

        op_sub->set_matrix_dst(&M_sub);
        AllocatorSinglePointer_new::alloc_from_with_scope(ator_tmp_preprocess, op_sub->get_wss_tmp_perform(), [&](AllocatorSinglePointer_new & ator){
            op_sub->perform_submit(q, &ator);
        });

        op_convert = convert_dcsx_dcsy<T,I>::make();
        op_convert->set_matrix_src(&M_sub);
        op_convert->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
        wss_tmp_perform_overlap = std::max(wss_tmp_perform_overlap, op_convert->get_wss_tmp_perform());

        M_sub.free();

        ator_tmp_wrapper.unset_wrapper();
    }

    wss_tmp_perform = wss_tmp_perform_linear + wss_tmp_perform_overlap;

    called_preprocess = true;

    stacktimer::pop();
}



template<typename T, typename I>
size_t submatrix_dcsx_dcsy<T,I>::get_dst_nnz()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return dst_nnz;
}



template<typename T, typename I>
size_t submatrix_dcsx_dcsy<T,I>::get_wss_tmp_perform()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return wss_tmp_perform;
}



template<typename T, typename I>
void submatrix_dcsx_dcsy<T,I>::perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    stacktimer::push("submatrix_dcsx_dcsy::perform_submit");

    if(!called_preprocess) eslog::error("preprocess has not been called\n");
    if(ator_tmp_perform->get_capacity() < wss_tmp_perform) eslog::error("insufficient tmp allocator capacity\n");
    if(M_dst == nullptr) eslog::error("destination matrix is not set\n");
    if(!M_dst->ator->is_data_accessible_gpu()) eslog::error("destination matrix must be gpu-accessible\n");
    if((row_end - row_start) != M_dst->nrows || (col_end - col_start) != M_dst->ncols) eslog::error("wrong output matrix size\n");
    if(M_dst->nnz != dst_nnz) eslog::error("wrong output matrix nnz\n");
    if(M_dst->order != dst_order) eslog::error("destination matrix order does not match the previously provided\n");

    if(!called_perform) {
        if(M_src->order == dst_order) {
            op_sub->set_matrix_dst(M_dst);
        } else {
            op_convert->set_matrix_dst(M_dst);
        }

        called_perform = true;
    }

    if(M_src->order == dst_order) {
        op_sub->perform_submit(q, ator_tmp_perform);
    } else {
        allocators_tmp_perform_scope(ator_tmp_perform, wss_tmp_perform_linear, wss_tmp_perform_overlap,
          [&](AllocatorArena_new & ator_tmp_perform_linear, AllocatorSinglePointer_new & ator_tmp_perform_overlap){
            ator_tmp_wrapper.set_wrapper(&ator_tmp_perform_linear);

            M_sub.alloc();
            op_sub->perform_submit(q, &ator_tmp_perform_overlap);
            op_convert->perform_submit(q, &ator_tmp_perform_overlap);
            M_sub.free();

            ator_tmp_wrapper.unset_wrapper();
        });
    }

    stacktimer::pop();
}



#define INSTANTIATE_T_I(T,I) \
template class submatrix_dcsx_dcsy<T,I>;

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
