
#ifdef HAVE_CUDA

#include "wrappers/cuda/operations/w_cuda_supervector_ddnx_ddnx_noncontig.h"

#include "wrappers/cuda/common_cuda_mgm.h"
#include "wrappers/cuda/common_internal.cuh"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I, typename OP>
__global__
static void do_supervector(T * src, T * dst, I * map, I src_size, OP op)
{
    I idx = blockIdx.x * blockDim.x + threadIdx.x;
    I stride = blockDim.x * gridDim.x;

    for(I i_src = idx; i_src < src_size; i_src += stride) {
        I i_dst = map[i_src];
        op(dst[i_dst], src[i_src]);
    }
}



template<typename T, typename I>
static void helper_internal_perform_submit(gpu::mgm::queue & q, VectorDenseView_new<T> * d_vec_src, VectorDenseView_new<T> * d_vec_dst, VectorDenseView_new<I> * d_map, typename supervector_ddnx_ddnx_noncontig<T,I>::mode mode_val)
{
    if(d_vec_src->size == 0) {
        return;
    }

    if(d_map == nullptr) {
        CHECK(cudaMemcpyAsync(d_vec_dst->vals, d_vec_src->vals, d_vec_src->size * sizeof(T), cudaMemcpyDefault, q->stream));
    }
    if(d_map != nullptr) {
        using mode = typename supervector_ddnx_ddnx_noncontig<T,I>::mode;
        int tpb = 256;
        int bpg_1 = 1000;
        int bpg_2 = d_vec_src->size / tpb / 4 + 1;
        int bpg = std::min(bpg_1, bpg_2);
        switch(mode_val) {
            case mode::assign: {
                auto op = [] __device__ (T & dst, T src){ dst = src; };
                do_supervector<T,I><<< bpg, tpb, 0, q->stream >>>(d_vec_src->vals, d_vec_dst->vals, d_map->vals, d_vec_src->size, op);
                CHECK(cudaPeekAtLastError());
                break;
            }
            case mode::accumulate: {
                auto op = [] __device__ (T & dst, T src){ myGenericAdd(&dst, src); };
                do_supervector<T,I><<< bpg, tpb, 0, q->stream >>>(d_vec_src->vals, d_vec_dst->vals, d_map->vals, d_vec_src->size, op);
                CHECK(cudaPeekAtLastError());
                break;
            }
            case mode::accumulate_atomic: {
                auto op = [] __device__ (T & dst, T src){ myAtomicAdd(&dst, src); };
                do_supervector<T,I><<< bpg, tpb, 0, q->stream >>>(d_vec_src->vals, d_vec_dst->vals, d_map->vals, d_vec_src->size, op);
                CHECK(cudaPeekAtLastError());
                break;
            }
            default: {
                eslog::error("wrong mode\n");
            }
        }
    }
}



template<typename T, typename I>
void w_cuda_supervector_ddnx_ddnx_noncontig<T,I>::internal_perform_submit(gpu::mgm::queue & q)
{
    helper_internal_perform_submit<T,I>(q, d_vec_src, d_vec_dst, d_map, mode_val);
}



#define INSTANTIATE_T_I(T,I) \
template class w_cuda_supervector_ddnx_ddnx_noncontig<T,I>;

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
