
#ifdef HAVE_ROCM

#include "wrappers/rocm/operations/w_rocm_submatrix_dcsx_ddny_prune.h"

#include <rocprim/rocprim.hpp>

#include "wrappers/rocm/common_rocm_mgm.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
__global__
static void calc_start_end_ptrs(I * src_ptrs, I * src_idxs, I * start_ptrs, I * end_ptrs, size_t start_primary, size_t start_secdary, size_t end_secdary)
{
    I prim_dst = gridDim.x - blockIdx.x - 1; // because my matrices are heavier towards the bottom, so assign the longest blocks with blockIdx.x=0, and hope that it executes first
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



template<typename T, typename I, bool EQUAL_ORDER>
__global__
static void do_dst_submatrix_nz(I * map_ipp_start, I * map_ipp_end, I * map_isi_isp, I * src_idxs, T * src_vals, T * dst_vals, size_t dst_ld, I start_primary, I start_secdary)
{
    I ipp = gridDim.x - blockIdx.x - 1; // because my matrices are heavier towards the bottom, so assign the longest blocks with blockIdx.x=0, and hope that it executes first

    I src_start = map_ipp_start[ipp];
    I src_end = map_ipp_end[ipp];
    for(I i_src = src_start + threadIdx.x; i_src < src_end; i_src += blockDim.x) {
        I iss = src_idxs[i_src];
        I isi = iss - start_secdary;
        I isp = ((map_isi_isp == nullptr) ? isi : map_isi_isp[isi]);
        T val = src_vals[i_src];
        I ipd;
        I isd;
        if constexpr(EQUAL_ORDER) {
            ipd = ipp;
            isd = isp;
        } else {
            ipd = isp;
            isd = ipp;
        }
        dst_vals[ipd * dst_ld + isd] = val;
    }
}



template<typename I>
__global__
static void mark_nonempty_primary(I size_primary, I * start_ptrs, I * end_ptrs, I * marks)
{
    I idx = blockIdx.x * blockDim.x + threadIdx.x;
    I stride = blockDim.x * gridDim.x;
    for(I ip = idx; ip < size_primary; ip += stride) {
        I start = start_ptrs[ip];
        I end = end_ptrs[ip];
        marks[ip] = ((start == end) ? 0 : 1);
    }
}



template<typename I>
__global__
static void mark_nonempty_secdary(I * start_ptrs, I * end_ptrs, I * src_idxs, I * marks, I start_secdary)
{
    I ip = (I)blockIdx.x;

    I start = start_ptrs[ip];
    I end = end_ptrs[ip];
    for(I i = start + threadIdx.x; i < end; i += blockDim.x) {
        I iss = src_idxs[i];
        I isi = iss - start_secdary;
        marks[isi] = 1;
    }
}



template<typename I>
__global__
static void calc_map_ixd_ixi(I * preceeding_nonempty_primary, I * map_ipp_ipi, I * nonempty_interm_primary, I size_primary_sub)
{
    I idx = blockIdx.x * blockDim.x + threadIdx.x;
    I stride = blockDim.x * gridDim.x;
    for(I ipi = idx; ipi < size_primary_sub; ipi += stride) {
        if(nonempty_interm_primary[ipi] != 0) {
            I ipp = preceeding_nonempty_primary[ipi];
            map_ipp_ipi[ipp] = ipi;
        }
    }
}



template<typename I>
__global__
static void inverse_map(I * map_src, I * map_dst, I count)
{
    I idx = blockIdx.x * blockDim.x + threadIdx.x;
    I stride = blockDim.x * gridDim.x;
    for(I i_src = idx; i_src < count; i_src += stride) {
        I i_dst = map_src[i_src];
        map_dst[i_dst] = i_src;
    }
}



template<typename T, typename I>
__global__
static void do_map(T * src, T * dst, I * map_dst_to_src, I count)
{
    I idx = blockIdx.x * blockDim.x + threadIdx.x;
    I stride = blockDim.x * gridDim.x;
    for(I i_dst = idx; i_dst < count; i_dst += stride) {
        I i_src = map_dst_to_src[i_dst];
        dst[i_dst] = src[i_src];
    }
}



template<typename T>
__global__
static void do_custom_fill(T * dst, size_t size_primary, size_t size_secdary, size_t ld, T val)
{
    for(size_t ip = blockIdx.x; ip < size_primary; ip += gridDim.x) {
        T * sub = dst + ip * ld;
        for(size_t is = threadIdx.x; is < size_secdary; is += blockDim.x) {
            sub[is] = val;
        }
    }
}



template<typename T, typename I>
void w_rocm_submatrix_dcsx_ddny_prune<T,I>::internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess)
{
    size_t size_primary_sub = primary_end - primary_start;
    size_t size_secdary_sub = secdary_end - secdary_start;

    VectorDenseData_new<I> map_ipi_start;
    map_ipi_start.set_and_alloc(size_primary_sub, ator_tmp_preprocess);

    VectorDenseData_new<I> map_ipi_end;
    map_ipi_end.set_and_alloc(size_primary_sub, ator_tmp_preprocess);

    if(size_primary_sub > 0) {
        calc_start_end_ptrs<T,I><<<size_primary_sub,256,0,q->stream>>>(M_src->ptrs, M_src->idxs, map_ipi_start.vals, map_ipi_end.vals, primary_start, secdary_start, secdary_end);
        CHECK(hipPeekAtLastError());
    }

    prn_size_primary = size_primary_sub;
    if(prune_primary) {
        VectorDenseData_new<I> nonempty_interm_primary;
        nonempty_interm_primary.set_and_alloc(size_primary_sub + 1, ator_tmp_preprocess);

        mark_nonempty_primary<I><<<16,256,0,q->stream>>>(size_primary_sub, map_ipi_start.vals, map_ipi_end.vals, nonempty_interm_primary.vals);
        CHECK(hipPeekAtLastError());

        VectorDenseData_new<I> preceeding_nonempty_primary;
        preceeding_nonempty_primary.set_and_alloc(size_primary_sub + 1, ator_tmp_preprocess);

        {
            size_t wss_tmp_scan = 0;
            CHECK(rocprim::exclusive_scan(nullptr, wss_tmp_scan, nonempty_interm_primary.vals, preceeding_nonempty_primary.vals, I{0}, size_primary_sub + 1, [] __device__ (I a, I b){return a+b;}, q->stream));
            ator_tmp_preprocess->scope(wss_tmp_scan, [&](void * ws_tmp_scan){
                CHECK(rocprim::exclusive_scan(ws_tmp_scan, wss_tmp_scan, nonempty_interm_primary.vals, preceeding_nonempty_primary.vals, I{0}, size_primary_sub + 1, [] __device__ (I a, I b){return a+b;}, q->stream));
            });
        }

        I prn_size_primary_tmp;
        gpu::mgm::template copy_submit<I>(q, &prn_size_primary_tmp, &preceeding_nonempty_primary.vals[size_primary_sub], 1);
        gpu::mgm::queue_wait(q);
        prn_size_primary = prn_size_primary_tmp;

        map_ipp_ipi.set_and_alloc(prn_size_primary, ator_persistent);

        calc_map_ixd_ixi<I><<<16,256,0,q->stream>>>(preceeding_nonempty_primary.vals, map_ipp_ipi.vals, nonempty_interm_primary.vals, size_primary_sub);
        CHECK(hipPeekAtLastError());

        nonempty_interm_primary.free();
        preceeding_nonempty_primary.free();

        map_ipp_start.set_and_alloc(prn_size_primary, ator_persistent);

        map_ipp_end.set_and_alloc(prn_size_primary, ator_persistent);

        do_map<I,I><<<4,256,0,q->stream>>>(map_ipi_start.vals, map_ipp_start.vals, map_ipp_ipi.vals, prn_size_primary);
        CHECK(hipPeekAtLastError());

        do_map<I,I><<<4,256,0,q->stream>>>(map_ipi_end.vals, map_ipp_end.vals, map_ipp_ipi.vals, prn_size_primary);
        CHECK(hipPeekAtLastError());

        map_ipi_start.free();
        map_ipi_end.free();
    } else {
        map_ipp_start.set_and_alloc(size_primary_sub, ator_persistent);

        map_ipp_end.set_and_alloc(size_primary_sub, ator_persistent);

        gpu::mgm::copy_submit(q, map_ipi_start, map_ipp_start);
        gpu::mgm::copy_submit(q, map_ipi_end, map_ipp_end);
        
        map_ipi_start.free();
        map_ipi_end.free();
    }

    prn_size_secdary = size_secdary_sub;
    if(prune_secdary) {
        VectorDenseData_new<I> nonempty_interm_secdary;
        nonempty_interm_secdary.set_and_alloc(size_secdary_sub + 1, ator_tmp_preprocess);

        gpu::mgm::memset_submit(q, nonempty_interm_secdary.vals, nonempty_interm_secdary.size * sizeof(I), 0);

        if(prn_size_primary > 0) {
            mark_nonempty_secdary<I><<<prn_size_primary,256,0,q->stream>>>(map_ipp_start.vals, map_ipp_end.vals, M_src->idxs, nonempty_interm_secdary.vals, secdary_start);
            CHECK(hipPeekAtLastError());
        }

        VectorDenseData_new<I> preceeding_nonempty_secdary;
        preceeding_nonempty_secdary.set_and_alloc(size_secdary_sub + 1, ator_tmp_preprocess);

        {
            size_t wss_tmp_scan = 0;
            CHECK(rocprim::exclusive_scan(nullptr, wss_tmp_scan, nonempty_interm_secdary.vals, preceeding_nonempty_secdary.vals, I{0}, size_secdary_sub + 1, [] __device__ (I a, I b){return a+b;}, q->stream));
            ator_tmp_preprocess->scope(wss_tmp_scan, [&](void * ws_tmp_scan){
                CHECK(rocprim::exclusive_scan(ws_tmp_scan, wss_tmp_scan, nonempty_interm_secdary.vals, preceeding_nonempty_secdary.vals, I{0}, size_secdary_sub + 1, [] __device__ (I a, I b){return a+b;}, q->stream));
            });
        }

        I prn_size_secdary_tmp;
        gpu::mgm::template copy_submit<I>(q, &prn_size_secdary_tmp, &preceeding_nonempty_secdary.vals[size_secdary_sub], 1);
        gpu::mgm::queue_wait(q);
        prn_size_secdary = prn_size_secdary_tmp;

        map_isp_isi.set_and_alloc(prn_size_secdary, ator_persistent);

        calc_map_ixd_ixi<I><<<4,256,0,q->stream>>>(preceeding_nonempty_secdary.vals, map_isp_isi.vals, nonempty_interm_secdary.vals, size_secdary_sub);
        CHECK(hipPeekAtLastError());

        nonempty_interm_secdary.free();
        preceeding_nonempty_secdary.free();

        map_isi_isp.set_and_alloc(size_secdary_sub, ator_persistent);

        inverse_map<I><<<4,256,0,q->stream>>>(map_isp_isi.vals, map_isi_isp.vals, prn_size_secdary);
        CHECK(hipPeekAtLastError());
    }

    wss_tmp_perform = 0;
}



template<typename T, typename I>
void w_rocm_submatrix_dcsx_ddny_prune<T,I>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * /*ator_tmp_perform*/)
{
    if(primary_start == primary_end || secdary_start == secdary_end) {
        return;
    }

    if(gpu::mgm::queue_is_graph_capturing(q)) {
        size_t tpb = 256;
        size_t bpg = M_dst->get_size_primary() / 4 + 1;
        do_custom_fill<T><<< bpg, tpb, 0, q->stream >>>(M_dst->vals, M_dst->get_size_primary(), M_dst->get_size_secdary(), M_dst->ld, 0);
        CHECK(hipPeekAtLastError());
    } else {
        CHECK(hipMemset2DAsync(M_dst->vals, M_dst->ld * sizeof(T), 0, M_dst->get_size_secdary() * sizeof(T), M_dst->get_size_primary(), q->stream));
    }

    if(prn_size_primary > 0) {
        if(M_src->order == M_dst->order) {
            do_dst_submatrix_nz<T,I,true ><<<prn_size_primary,256,0,q->stream>>>(map_ipp_start.vals, map_ipp_end.vals, prune_secdary ? map_isi_isp.vals : nullptr, M_src->idxs, M_src->vals, M_dst->vals, M_dst->ld, primary_start, secdary_start);
            CHECK(hipPeekAtLastError());
        } else {
            do_dst_submatrix_nz<T,I,false><<<prn_size_primary,256,0,q->stream>>>(map_ipp_start.vals, map_ipp_end.vals, prune_secdary ? map_isi_isp.vals : nullptr, M_src->idxs, M_src->vals, M_dst->vals, M_dst->ld, primary_start, secdary_start);
            CHECK(hipPeekAtLastError());
        }
    }
}



#define INSTANTIATE_T_I(T,I) \
template class w_rocm_submatrix_dcsx_ddny_prune<T,I>;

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
