
#include "gpu/operations/submatrix_dcsx_dcsx_prune.h"

#include "basis/utilities/stacktimer.h"
#include "wrappers/cuda/operations/w_cuda_submatrix_dcsx_dcsx_prune.h"
#include "wrappers/rocm/operations/w_rocm_submatrix_dcsx_dcsx_prune.h"
#include "wrappers/oneapi/operations/w_oneapi_submatrix_dcsx_dcsx_prune.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
std::unique_ptr<submatrix_dcsx_dcsx_prune<T,I>> submatrix_dcsx_dcsx_prune<T,I>::make()
{
    // feel free to make this runtime ifs based on ecf or env
    #ifdef ESPRESO_USE_WRAPPER_GPU_CUDA
        return std::make_unique<w_cuda_submatrix_dcsx_dcsx_prune<T,I>>();
    #endif
    #ifdef ESPRESO_USE_WRAPPER_GPU_ROCM
        return std::make_unique<w_rocm_submatrix_dcsx_dcsx_prune<T,I>>();
    #endif
    #ifdef ESPRESO_USE_WRAPPER_GPU_ONEAPI
        return std::make_unique<w_oneapi_submatrix_dcsx_dcsx_prune<T,I>>();
    #endif
    eslog::error("wrapper for submatrix_dcsx_dcsx_prune not available\n");
}



template<typename T, typename I>
void submatrix_dcsx_dcsx_prune<T,I>::set_bounds(size_t row_start_, size_t row_end_, size_t col_start_, size_t col_end_)
{
    if(called_set_bounds) eslog::error("bounds are already set\n");

    row_start = row_start_;
    row_end = row_end_;
    col_start = col_start_;
    col_end = col_end_;

    called_set_bounds = true;
}



template<typename T, typename I>
void submatrix_dcsx_dcsx_prune<T,I>::set_matrix_src(MatrixCsxView_new<T,I> * M_src_)
{
    if(M_src != nullptr) eslog::error("source matrix is already set\n");
    if(M_src_ == nullptr) eslog::error("source matrix cannot be nullptr\n");

    M_src = M_src_;
}



template<typename T, typename I>
void submatrix_dcsx_dcsx_prune<T,I>::set_pruning(bool prune_rows_, bool prune_cols_)
{
    if(called_set_pruning) eslog::error("pruning is already set\n");

    prune_rows = prune_rows_;
    prune_cols = prune_cols_;

    called_set_pruning = true;
}



template<typename T, typename I>
void submatrix_dcsx_dcsx_prune<T,I>::preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess)
{
    stacktimer::push("submatrix_dcsx_dcsx_prune::preprocess_submit");

    if(!called_set_bounds) eslog::error("bounds are not set\n");
    if(!called_set_pruning) eslog::error("pruning is not set\n");
    if(called_preprocess) eslog::error("preprocess has already been called\n");
    if(M_src == nullptr) eslog::error("source matrix is not set\n");
    if(!M_src->ator->is_data_accessible_gpu()) eslog::error("source matrix must be gpu-accessible\n");
    if(row_start > row_end || row_end > M_src->nrows || col_start > col_end || col_end > M_src->ncols) eslog::error("wrong bounds\n");

    primary_start = ((M_src->order == 'R') ? row_start : col_start);
    primary_end = ((M_src->order == 'R') ? row_end : col_end);
    secdary_start = ((M_src->order == 'R') ? col_start : row_start);
    secdary_end = ((M_src->order == 'R') ? col_end : row_end);
    
    prune_primary = ((M_src->order == 'R') ? prune_rows : prune_cols);
    prune_secdary = ((M_src->order == 'R') ? prune_cols : prune_rows);

    this->internal_preprocess_submit(q, ator_persistent, ator_tmp_preprocess);

    called_preprocess = true;

    stacktimer::pop();
}



template<typename T, typename I>
size_t submatrix_dcsx_dcsx_prune<T,I>::get_dst_nrows()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return (M_src->order == 'R' ? prn_size_primary : prn_size_secdary);
}



template<typename T, typename I>
size_t submatrix_dcsx_dcsx_prune<T,I>::get_dst_ncols()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return (M_src->order == 'R' ? prn_size_secdary : prn_size_primary);
}



template<typename T, typename I>
size_t submatrix_dcsx_dcsx_prune<T,I>::get_dst_nnz()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return dst_nnz;
}



template<typename T, typename I>
size_t submatrix_dcsx_dcsx_prune<T,I>::get_wss_tmp_perform()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return wss_tmp_perform;
}



template<typename T, typename I>
VectorDenseView_new<I> submatrix_dcsx_dcsx_prune<T,I>::get_nonempty_rows()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");
    if(!prune_rows) eslog::error("rows are not pruned\n");

    return ((M_src->order == 'R') ? map_ipd_ipi : map_isd_isi);
}



template<typename T, typename I>
VectorDenseView_new<I> submatrix_dcsx_dcsx_prune<T,I>::get_nonempty_cols()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");
    if(!prune_cols) eslog::error("cols are not pruned\n");

    return ((M_src->order == 'R') ? map_isd_isi : map_ipd_ipi);
}



template<typename T, typename I>
void submatrix_dcsx_dcsx_prune<T,I>::set_matrix_dst(MatrixCsxView_new<T,I> * M_dst_)
{
    if(M_dst != nullptr) eslog::error("destination matrix is already set\n");
    if(M_dst_ == nullptr) eslog::error("destination matrix cannot be nullptr\n");

    M_dst = M_dst_;
}



template<typename T, typename I>
void submatrix_dcsx_dcsx_prune<T,I>::perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    stacktimer::push("submatrix_dcsx_dcsx_prune::perform_submit");

    if(!called_preprocess) eslog::error("preprocess has not been called\n");
    if(ator_tmp_perform->get_capacity() < wss_tmp_perform) eslog::error("insufficient tmp allocator capacity\n");
    if(M_dst == nullptr) eslog::error("destination matrix is not set\n");
    if(!M_dst->ator->is_data_accessible_gpu()) eslog::error("destination matrix must be gpu-accessible\n");
    if(M_src->order != M_dst->order) eslog::error("matrix order does not match\n");
    if(M_dst->nrows != get_dst_nrows() || M_dst->ncols != get_dst_ncols()) eslog::error("wrong output matrix size\n");
    if(M_dst->nnz != dst_nnz) eslog::error("wrong output matrix nnz\n");

    this->internal_perform_submit(q, ator_tmp_perform);

    stacktimer::pop();
}



#define INSTANTIATE_T_I(T,I) \
template class submatrix_dcsx_dcsx_prune<T,I>;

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
