
#ifdef HAVE_ONEAPI

#include "wrappers/oneapi/operations/w_oneapi_submatrix_dcsx_ddny.h"

#include "wrappers/oneapi/common_oneapi_mgm.h"
#include "wrappers/oneapi/common_oneblas.h"

#include "gpu/operations/lincomb_ddnx_ddnx_ddnx.h"



namespace espreso {
namespace gpu {
namespace operations {



namespace {
    template<typename T, typename I>
    struct functor_calc_start_end_ptrs
    {
        I * src_ptrs;
        I * src_idxs;
        I * start_ptrs;
        I * end_ptrs;
        size_t start_primary;
        size_t start_secdary;
        size_t end_secdary;
        functor_calc_start_end_ptrs(I * src_ptrs_, I * src_idxs_, I * start_ptrs_, I * end_ptrs_, size_t start_primary_, size_t start_secdary_, size_t end_secdary_)
            : src_ptrs(src_ptrs_)
            , src_idxs(src_idxs_)
            , start_ptrs(start_ptrs_)
            , end_ptrs(end_ptrs_)
            , start_primary(start_primary_)
            , start_secdary(start_secdary_)
            , end_secdary(end_secdary_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            I prim_dst = item.get_group_range().size() - item.get_group_linear_id() - 1; // because my matrices are heavier towards the bottom, so assign the longest blocks with blockIdx.x=0, and hope that they are executed first
            I prim_src = prim_dst + start_primary;

            I start = src_ptrs[prim_src];
            I end = src_ptrs[prim_src+1];
            if(item.get_local_linear_id() == 0) {
                start_ptrs[prim_dst] = start;
                end_ptrs[prim_dst] = end;
            }
            group_barrier(item.get_group());
            for(I i = start + item.get_local_linear_id(); i < end-1; i += item.get_local_range().size()) {
                I secdary_curr = src_idxs[i];
                I secdary_next = src_idxs[i+1];
                if(secdary_curr < start_secdary && start_secdary <= secdary_next) {
                    start_ptrs[prim_dst] = i+1;
                }
                if(secdary_curr < end_secdary && end_secdary <= secdary_next) {
                    end_ptrs[prim_dst] = i+1;
                }
            }
            group_barrier(item.get_group());
            if(item.get_local_linear_id() == 0) {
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
    };



    template<typename T, typename I, bool SAME_ORDER>
    struct functor_submatrix_csx_dny_vals
    {
        I * start_ptrs;
        I * end_ptrs;
        I * src_idxs;
        T * src_vals;
        T * dst_vals;
        I dst_ld;
        I src_secdary_start;
        functor_submatrix_csx_dny_vals(I * start_ptrs_, I * end_ptrs_, I * src_idxs_, T * src_vals_, T * dst_vals_, I dst_ld_, I src_secdary_start_)
            : start_ptrs(start_ptrs_)
            , end_ptrs(end_ptrs_)
            , src_idxs(src_idxs_)
            , src_vals(src_vals_)
            , dst_vals(dst_vals_)
            , dst_ld(dst_ld_)
            , src_secdary_start(src_secdary_start_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            I ipi = item.get_group_linear_id();
            I start = start_ptrs[ipi];
            I end = end_ptrs[ipi];
            for(I i = start + item.get_local_linear_id(); i < end; i += item.get_local_range().size()) {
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
    };
}



template<typename T, typename I>
void w_oneapi_submatrix_dcsx_ddny<T,I>::internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * /*ator_tmp_preprocess*/)
{
    size_t size_primary_sub = primary_end - primary_start;
    // size_t size_secdary_sub = secdary_end - secdary_start;

    map_ipi_start.set_and_alloc(size_primary_sub, ator_persistent);
    map_ipi_end.set_and_alloc(size_primary_sub, ator_persistent);

    if(size_primary_sub != 0) {
        size_t group_size = 256;
        size_t group_count = size_primary_sub;
        sycl::nd_range<1> range(group_count * group_size, group_size);
        q->q.parallel_for(range, functor_calc_start_end_ptrs<T,I>(M_src->ptrs, M_src->idxs, map_ipi_start.vals, map_ipi_end.vals, primary_start, secdary_start, secdary_end));
    }

    wss_tmp_perform = 0;
}



template<typename T, typename I>
void w_oneapi_submatrix_dcsx_ddny<T,I>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * /*ator_tmp_perform*/)
{
    if(primary_start == primary_end || secdary_start == secdary_end) {
        return;
    }

    // my implementation is ~10% faster and async
    // I should really create a fill_dnx operation
    lincomb_ddnx_ddnx_ddnx<T>::submit_all(q, M_dst, T{0}, nullptr, T{0}, nullptr);
    // oneblas::row_major::imatcopy(q->q, onemkl::transpose::nontrans, M_dst->get_size_primary(), M_dst->get_size_secdary(), T{0}, M_dst->vals, M_dst->ld, M_dst->ld);

    size_t sub_size_primary = primary_end - primary_start;

    size_t group_size = 256;
    size_t group_count = sub_size_primary;
    sycl::nd_range<1> range(group_count * group_size, group_size);
    if(M_src->order == M_dst->order) {
        q->q.parallel_for(range, functor_submatrix_csx_dny_vals<T,I,true>(map_ipi_start.vals, map_ipi_end.vals, M_src->idxs, M_src->vals, M_dst->vals, M_dst->ld, secdary_start));
    }
    else {
        q->q.parallel_for(range, functor_submatrix_csx_dny_vals<T,I,false>(map_ipi_start.vals, map_ipi_end.vals, M_src->idxs, M_src->vals, M_dst->vals, M_dst->ld, secdary_start));
    }
}



#define INSTANTIATE_T_I(T,I) \
template class w_oneapi_submatrix_dcsx_ddny<T,I>;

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
