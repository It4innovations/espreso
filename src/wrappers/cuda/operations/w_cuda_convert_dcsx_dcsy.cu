
#ifdef HAVE_CUDA

#include "wrappers/cuda/operations/w_cuda_convert_dcsx_dcsy.h"

#include "wrappers/cuda/common_cuda_mgm.h"

#include <cub/device/device_radix_sort.cuh>



namespace espreso {
namespace gpu {
namespace operations {



template<typename I>
__global__ void init_linear(I * data, I count)
{
    I idx = (I)blockIdx.x * blockDim.x + threadIdx.x;
    I stride = (I)blockDim.x * gridDim.x;
    for(I i = idx; i < count; i += stride) data[i] = i;
}



template<typename I>
__global__ void sorted_src_idxs_to_dst_ptrs(I * csr_rowptrs, I * ijv_rowidxs_sorted, I nrows, I nnz)
{
    I idx = (I)blockIdx.x * blockDim.x + threadIdx.x;
    I stride = (I)blockDim.x * gridDim.x;
    for(I i = idx; i < nnz-1; i += stride) {
        I curr_row = ijv_rowidxs_sorted[i];
        I next_row = ijv_rowidxs_sorted[i+1];
        for(I r = curr_row; r < next_row; r++) csr_rowptrs[r+1] = i+1;
    }
    if(idx == stride-1) {
        if(nnz > 0) {
            I lastrow = ijv_rowidxs_sorted[nnz-1];
            for(I r = lastrow; r < nrows; r++) csr_rowptrs[r+1] = nnz;

            I firstrow = ijv_rowidxs_sorted[0];
            for(I r = 0; r <= firstrow; r++) csr_rowptrs[r] = 0;
        } else {
            csr_rowptrs[0] = 0;
        }
    }
}



template<typename I>
__global__ void src_ptrs_to_sorted_dst_idxs(I * ptrs, I * sorted_idxs)
{
    I ip = blockIdx.x;
    I start = ptrs[ip] + threadIdx.x;
    I end = ptrs[ip+1];
    for(I i = start; i < end; i += blockDim.x) {
        sorted_idxs[i] = ip;
    }
}



template<typename T, typename I>
__global__ void permutation(T * output, T const * input, I const * map, I count)
{
    I idx = (I)blockIdx.x * blockDim.x + threadIdx.x;
    I stride = (I)blockDim.x * gridDim.x;
    for(I i = idx; i < count; i += stride) {
        output[i] = input[map[i]];
    }
}



template<typename I>
struct w_cuda_convert_dcsx_dcsy_data
{
    VectorDenseData_new<I> tmp_vec_1;
    VectorDenseData_new<I> permutation;
    VectorDenseData_new<I> src_idxs_sorted;
    AllocatorWrapper_new ator_tmp;
    size_t wss_tmp_perform_sort;
};



template<typename T, typename I>
w_cuda_convert_dcsx_dcsy<T,I>::w_cuda_convert_dcsx_dcsy() = default;



template<typename T, typename I>
w_cuda_convert_dcsx_dcsy<T,I>::~w_cuda_convert_dcsx_dcsy() = default;



template<typename T, typename I>
void w_cuda_convert_dcsx_dcsy<T,I>::internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/)
{
    data = std::make_unique<w_cuda_convert_dcsx_dcsy_data<I>>();

    data->ator_tmp.set_wrapper(AllocatorGPU_new::get_singleton());

    data->tmp_vec_1.set(M_src->nnz, &data->ator_tmp);
    data->permutation.set(M_src->nnz, &data->ator_tmp);
    data->src_idxs_sorted.set(M_src->nnz, &data->ator_tmp);

    CHECK(cub::DeviceRadixSort::SortPairs(nullptr, data->wss_tmp_perform_sort, (I*)nullptr, (I*)nullptr, (I*)nullptr, (I*)nullptr, M_src->nnz, 0, utils::msb(M_src->get_size_secdary()), q->stream));

    wss_tmp_perform = 0;
    wss_tmp_perform += data->tmp_vec_1.get_memory_impact();
    wss_tmp_perform += data->permutation.get_memory_impact();
    wss_tmp_perform += data->src_idxs_sorted.get_memory_impact();
    wss_tmp_perform += utils::round_up(data->wss_tmp_perform_sort, data->ator_tmp.get_align());

    data->ator_tmp.unset_wrapper();
}



template<typename T, typename I>
void w_cuda_convert_dcsx_dcsy<T,I>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    AllocatorArena_new ator_tmp_arena(ator_tmp_perform, ator_tmp_perform->get_pointer(), ator_tmp_perform->get_capacity());
    data->ator_tmp.set_wrapper(&ator_tmp_arena);

    data->tmp_vec_1.alloc();
    data->permutation.alloc();
    data->src_idxs_sorted.alloc();
    void * ws_tmp_perform_sort = data->ator_tmp.alloc(data->wss_tmp_perform_sort);

    int gpu_idx = -1;
    CHECK(cudaGetDevice(&gpu_idx));
    int smcount = -1;
    CHECK(cudaDeviceGetAttribute(&smcount, cudaDevAttrMultiProcessorCount, gpu_idx));

    {
        VectorDenseView_new<I> & linear = data->tmp_vec_1;

        init_linear<I><<< smcount, 256, 0, q->stream >>>(linear.vals, M_src->nnz);
        CHECK(cudaPeekAtLastError());
        CHECK(cub::DeviceRadixSort::SortPairs(ws_tmp_perform_sort, data->wss_tmp_perform_sort, M_src->idxs, data->src_idxs_sorted.vals, linear.vals, data->permutation.vals, M_src->nnz, 0, utils::msb(M_src->get_size_secdary()), q->stream));
    }

    sorted_src_idxs_to_dst_ptrs<I><<< smcount, 256, 0, q->stream >>>(M_dst->ptrs, data->src_idxs_sorted.vals, M_dst->get_size_primary(), M_src->nnz);
    CHECK(cudaPeekAtLastError());

    {
        VectorDenseView_new<I> & dst_idxs_sorted = data->tmp_vec_1;

        if(M_src->get_size_primary() > 0) {
            src_ptrs_to_sorted_dst_idxs<I><<< M_src->get_size_primary(), 256, 0, q->stream >>>(M_src->ptrs, dst_idxs_sorted.vals);
            CHECK(cudaPeekAtLastError());
        }

        permutation<I,I><<< smcount, 256, 0, q->stream >>>(M_dst->idxs, dst_idxs_sorted.vals, data->permutation.vals, M_src->nnz);
        CHECK(cudaPeekAtLastError());
    }

    permutation<T,I><<< smcount, 256, 0, q->stream >>>(M_dst->vals, M_src->vals, data->permutation.vals, M_src->nnz);
    CHECK(cudaPeekAtLastError());

    data->tmp_vec_1.free();
    data->permutation.free();
    data->src_idxs_sorted.free();
    data->ator_tmp.free(ws_tmp_perform_sort);

    data->ator_tmp.unset_wrapper();
}



#define INSTANTIATE_T_I(T,I) \
template class w_cuda_convert_dcsx_dcsy<T,I>;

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

#endif
