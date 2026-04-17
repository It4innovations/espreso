
#ifdef HAVE_CUDA

#include "wrappers/cuda/operations/w_cuda_subvector_ddnx_ddnx_noncontig.h"

#include "wrappers/cuda/common_cuda_mgm.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
__global__
static void do_subvector(T * src, T * dst, I * map, I dst_size)
{
    I idx = blockIdx.x * blockDim.x + threadIdx.x;
    I stride = blockDim.x * gridDim.x;

    for(I i_dst = idx; i_dst < dst_size; i_dst += stride) {
        I i_src = map[i_dst];
        dst[i_dst] = src[i_src];
    }
}



template<typename T, typename I>
void w_cuda_subvector_ddnx_ddnx_noncontig<T,I>::internal_perform_submit(gpu::mgm::queue & q)
{
    if(d_vec_dst->size == 0) {
        return;
    }

    if(d_map == nullptr) {
        CHECK(cudaMemcpyAsync(d_vec_dst->vals, d_vec_src->vals, d_vec_dst->size * sizeof(T), cudaMemcpyDefault, q->stream));
    }
    if(d_map != nullptr) {
        int tpb = 256;
        int bpg_1 = 1000;
        int bpg_2 = d_vec_dst->size / tpb / 4 + 1;
        int bpg = std::min(bpg_1, bpg_2);
        do_subvector<T,I><<< bpg, tpb, 0, q->stream >>>(d_vec_src->vals, d_vec_dst->vals, d_map->vals, d_vec_dst->size);
        CHECK(cudaPeekAtLastError());
    }
}



#define INSTANTIATE_T_I(T,I) \
template class w_cuda_subvector_ddnx_ddnx_noncontig<T,I>;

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
