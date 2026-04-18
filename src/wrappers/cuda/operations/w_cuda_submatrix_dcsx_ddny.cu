
#ifdef HAVE_CUDA

#include "wrappers/cuda/operations/w_cuda_submatrix_dcsx_ddny.h"

#include "wrappers/cuda/common_cuda_mgm.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
__global__
static void calc_start_end_ptrs(I * src_ptrs, I * src_idxs, I * start_ptrs, I * end_ptrs, size_t start_primary, size_t start_secdary, size_t end_secdary)
{
    I prim_dst = gridDim.x - blockIdx.x - 1; // because my matrices are heavier towards the bottom, so assign the longest blocks with blockIdx.x=0, and hope that cuda executes them first
    I prim_src = prim_dst + start_primary;

    I start = src_ptrs[prim_src];
    I end = src_ptrs[prim_src+1];
    if(threadIdx.x == 0) {
        start_ptrs[prim_dst] = start;
        end_ptrs[prim_dst] = end;
    }
    __syncthreads();
    for(I i = start + threadIdx.x; i < end-1; i += blockDim.x) {
        I secdary_curr = src_idxs[i];
        I secdary_next = src_idxs[i+1];
        if(secdary_curr < start_secdary && start_secdary <= secdary_next) {
            start_ptrs[prim_dst] = i+1;
        }
        if(secdary_curr < end_secdary && end_secdary <= secdary_next) {
            end_ptrs[prim_dst] = i+1;
        }
    }
    __syncthreads();
    if(threadIdx.x == 0) {
        if(start != end) {
            if(end_secdary <= src_idxs[start]) {
                end_ptrs[prim_dst] = start;
            }
            if(start_secdary > src_idxs[end-1]) {
                start_ptrs[prim_dst] = end;
            }
        }
    }
}



template<typename T, typename I, bool SAME_ORDER>
__global__
static void submatrix_csx_dny_vals(I * start_ptrs, I * end_ptrs, I * src_idxs, T * src_vals, T * dst_vals, I dst_ld, I src_primary_start, I src_secdary_start)
{
    I ipi = blockIdx.x;
    I ips = ipi + src_primary_start;
    I start = start_ptrs[ipi];
    I end = end_ptrs[ipi];
    for(I i = start + threadIdx.x; i < end; i += blockDim.x) {
        I iss = src_idxs[i];
        I isi = iss - src_secdary_start;
        T val = src_vals[i];
        if constexpr(SAME_ORDER) {
            I ipd = ipi;
            I isd = isi;
            dst_vals[ipd * dst_ld + isd] = val;
        }
        else {
            I ipd = isi;
            I isd = ipi;
            dst_vals[ipd * dst_ld + isd] = val;
        }
    }
}



template<typename T, typename I>
void w_cuda_submatrix_dcsx_ddny<T,I>::internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * /*ator_tmp_preprocess*/)
{
    size_t size_primary_sub = primary_end - primary_start;
    size_t size_secdary_sub = secdary_end - secdary_start;

    map_ipi_start.set_and_alloc(size_primary_sub, ator_persistent);
    map_ipi_end.set_and_alloc(size_primary_sub, ator_persistent);

    if(size_primary_sub != 0) {
        calc_start_end_ptrs<T,I><<<size_primary_sub,256,0,q->stream>>>(M_src->ptrs, M_src->idxs, map_ipi_start.vals, map_ipi_end.vals, primary_start, secdary_start, secdary_end);
        CHECK(cudaPeekAtLastError());
    }

    wss_tmp_perform = 0;
}



template<typename T, typename I>
void w_cuda_submatrix_dcsx_ddny<T,I>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * /*ator_tmp_perform*/)
{
    if(primary_start == primary_end || secdary_start == secdary_end) {
        return;
    }

    CHECK(cudaMemset2DAsync(M_dst->vals, M_dst->ld * sizeof(T), 0, M_dst->get_size_secdary() * sizeof(T), M_dst->get_size_primary(), q->stream));

    size_t sub_size_primary = primary_end - primary_start;

    if(M_src->order == M_dst->order) {
        submatrix_csx_dny_vals<T,I,true><<<sub_size_primary,256,0,q->stream>>>(map_ipi_start.vals, map_ipi_end.vals, M_src->idxs, M_src->vals, M_dst->vals, M_dst->ld, primary_start, secdary_start);
        CHECK(cudaPeekAtLastError());
    }
    else {
        submatrix_csx_dny_vals<T,I,false><<<sub_size_primary,256,0,q->stream>>>(map_ipi_start.vals, map_ipi_end.vals, M_src->idxs, M_src->vals, M_dst->vals, M_dst->ld, primary_start, secdary_start);
        CHECK(cudaPeekAtLastError());
    }
}



#define INSTANTIATE_T_I(T,I) \
template class w_cuda_submatrix_dcsx_ddny<T,I>;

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
