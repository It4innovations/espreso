
#ifdef HAVE_ONEAPI

#include "wrappers/oneapi/operations/w_oneapi_submatrix_dcsx_dcsx_prune.h"

#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-local-typedef"
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
#include <oneapi/dpl/execution>
#pragma clang diagnostic pop
#include <oneapi/dpl/async>
namespace onedpl = oneapi::dpl;

#include "wrappers/oneapi/common_oneapi_mgm.h"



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
            I prim_dst = item.get_group_range().size() - item.get_group_linear_id() - 1; // because my matrices are heavier towards the bottom, so assign the longest blocks with blockIdx.x=0, and hope that cuda executes them first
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



    template<typename I>
    struct functor_calc_nnz_per_prim
    {
        I * ptrs_start;
        I * ptrs_end;
        I * nnz_per_prim;
        I count;
        functor_calc_nnz_per_prim(I * ptrs_start_, I * ptrs_end_, I * nnz_per_prim_, I count_)
            : ptrs_start(ptrs_start_)
            , ptrs_end(ptrs_end_)
            , nnz_per_prim(nnz_per_prim_)
            , count(count_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            I idx = item.get_global_linear_id();
            I stride = item.get_global_range().size();
            for(I i = idx; i < count; i += stride) {
                nnz_per_prim[i] = ptrs_end[i] - ptrs_start[i];
            }
        }
    };



    template<typename T, typename I, bool PRUNE_SECDARY>
    struct functor_calc_dst_idxs_vals
    {
        I * map_ipd_start;
        I * map_ipd_end;
        I * map_isi_isd;
        I * src_idxs;
        T * src_vals;
        I * dst_ptrs;
        I * dst_idxs;
        T * dst_vals;
        I start_primary;
        I start_secdary;
        functor_calc_dst_idxs_vals(I * map_ipd_start_, I * map_ipd_end_, I * map_isi_isd_, I * src_idxs_, T * src_vals_, I * dst_ptrs_, I * dst_idxs_, T * dst_vals_, I start_primary_, I start_secdary_)
            : map_ipd_start(map_ipd_start_)
            , map_ipd_end(map_ipd_end_)
            , map_isi_isd(map_isi_isd_)
            , src_idxs(src_idxs_)
            , src_vals(src_vals_)
            , dst_ptrs(dst_ptrs_)
            , dst_idxs(dst_idxs_)
            , dst_vals(dst_vals_)
            , start_primary(start_primary_)
            , start_secdary(start_secdary_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            I ipd = item.get_group_range().size() - item.get_group_linear_id() - 1; // because my matrices are heavier towards the bottom, so assign the longest blocks with blockIdx.x=0, and hope that cuda executes them first

            I src_start = map_ipd_start[ipd];
            // I src_end = map_ipd_end[ipd];
            I dst_start = dst_ptrs[ipd];
            I dst_end = dst_ptrs[ipd+1];
            I nnz_prim = dst_end - dst_start;
            for(I i = item.get_local_linear_id(); i < nnz_prim; i += item.get_local_range().size()) {
                I i_dst = dst_start + i;
                I i_src = src_start + i;
                I iss = src_idxs[i_src];
                I isi = iss - start_secdary;
                I isd;
                if constexpr(PRUNE_SECDARY) isd = map_isi_isd[isi];
                else isd = isi;
                T val = src_vals[i_src];
                dst_idxs[i_dst] = isd;
                dst_vals[i_dst] = val;
            }
        }
    };



    template<typename I>
    struct functor_mark_nonempty_primary
    {
        I size_primary;
        I * start_ptrs;
        I * end_ptrs;
        I * marks;
        functor_mark_nonempty_primary(I size_primary_, I * start_ptrs_, I * end_ptrs_, I * marks_)
            : size_primary(size_primary_)
            , start_ptrs(start_ptrs_)
            , end_ptrs(end_ptrs_)
            , marks(marks_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            I idx = item.get_global_linear_id();
            I stride = item.get_global_range().size();
            for(I ip = idx; ip < size_primary; ip += stride) {
                I start = start_ptrs[ip];
                I end = end_ptrs[ip];
                marks[ip] = ((start == end) ? 0 : 1);
            }
        }
    };



    template<typename I>
    struct functor_mark_nonempty_secdary
    {
        I * start_ptrs;
        I * end_ptrs;
        I * src_idxs;
        I * marks;
        I start_secdary;
        functor_mark_nonempty_secdary(I * start_ptrs_, I * end_ptrs_, I * src_idxs_, I * marks_, I start_secdary_)
            : start_ptrs(start_ptrs_)
            , end_ptrs(end_ptrs_)
            , src_idxs(src_idxs_)
            , marks(marks_)
            , start_secdary(start_secdary_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            I ip = item.get_group_linear_id();

            I start = start_ptrs[ip];
            I end = end_ptrs[ip];
            for(I i = start + item.get_local_linear_id(); i < end; i += item.get_local_range().size()) {
                I iss = src_idxs[i];
                I isi = iss - start_secdary;
                marks[isi] = 1;
            }
        }
    };



    template<typename I>
    struct functor_calc_map_ixd_ixi
    {
        I * preceeding_nonempty_primary;
        I * map_ipd_ipi;
        I * nonempty_interm_primary;
        I size_primary_sub;
        functor_calc_map_ixd_ixi(I * preceeding_nonempty_primary_, I * map_ipd_ipi_, I * nonempty_interm_primary_, I size_primary_sub_)
            : preceeding_nonempty_primary(preceeding_nonempty_primary_)
            , map_ipd_ipi(map_ipd_ipi_)
            , nonempty_interm_primary(nonempty_interm_primary_)
            , size_primary_sub(size_primary_sub_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            I idx = item.get_global_linear_id();
            I stride = item.get_global_range().size();
            for(I ipi = idx; ipi < size_primary_sub; ipi += stride) {
                if(nonempty_interm_primary[ipi] != 0) {
                    I ipd = preceeding_nonempty_primary[ipi];
                    map_ipd_ipi[ipd] = ipi;
                }
            }
        }
    };



    template<typename I>
    struct functor_inverse_map
    {
        I * map_src;
        I * map_dst;
        I count;
        functor_inverse_map(I * map_src_, I * map_dst_, I count_)
            : map_src(map_src_)
            , map_dst(map_dst_)
            , count(count_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            I idx = item.get_global_linear_id();
            I stride = item.get_global_range().size();
            for(I i_src = idx; i_src < count; i_src += stride) {
                I i_dst = map_src[i_src];
                map_dst[i_dst] = i_src;
            }
        }
    };



    template<typename T, typename I>
    struct functor_do_map
    {
        T * src;
        T * dst;
        I * map_dst_to_src;
        I count;
        functor_do_map(T * src_, T * dst_, I * map_dst_to_src_, I count_)
            : src(src_)
            , dst(dst_)
            , map_dst_to_src(map_dst_to_src_)
            , count(count_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            I idx = item.get_global_linear_id();
            I stride = item.get_global_range().size();
            for(I i_dst = idx; i_dst < count; i_dst += stride) {
                I i_src = map_dst_to_src[i_dst];
                dst[i_dst] = src[i_src];
            }
        }
    };
}



template<typename T, typename I>
void w_oneapi_submatrix_dcsx_dcsx_prune<T,I>::internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess)
{
    size_t size_primary_sub = primary_end - primary_start;
    size_t size_secdary_sub = secdary_end - secdary_start;

    VectorDenseData_new<I> map_ipi_start;
    map_ipi_start.set_and_alloc(size_primary_sub, ator_tmp_preprocess);

    VectorDenseData_new<I> map_ipi_end;
    map_ipi_end.set_and_alloc(size_primary_sub, ator_tmp_preprocess);

    if(size_primary_sub > 0) {
        size_t group_size = 256;
        size_t group_count = size_primary_sub;
        sycl::nd_range<1> range(group_count * group_size, group_size);
        q->q.parallel_for(range, functor_calc_start_end_ptrs<T,I>(M_src->ptrs, M_src->idxs, map_ipi_start.vals, map_ipi_end.vals, primary_start, secdary_start, secdary_end));
    }

    prn_size_primary = size_primary_sub;
    if(prune_primary) {
        VectorDenseData_new<I> nonempty_interm_primary;
        nonempty_interm_primary.set_and_alloc(size_primary_sub + 1, ator_tmp_preprocess);

        {
            size_t group_size = 256;
            size_t group_count = 16;
            sycl::nd_range<1> range(group_count * group_size, group_size);
            q->q.parallel_for(range, functor_mark_nonempty_primary<I>(size_primary_sub, map_ipi_start.vals, map_ipi_end.vals, nonempty_interm_primary.vals));
        }

        VectorDenseData_new<I> preceeding_nonempty_primary;
        preceeding_nonempty_primary.set_and_alloc(size_primary_sub + 1, ator_tmp_preprocess);

        auto future_object = onedpl::experimental::exclusive_scan_async(onedpl::execution::make_device_policy(q->q), nonempty_interm_primary.vals, nonempty_interm_primary.vals + size_primary_sub + 1, preceeding_nonempty_primary.vals, I{0}, std::plus<I>());
        // future_object.wait(); // no need, there is q.wait() later anyway

        I prn_size_primary_tmp;
        gpu::mgm::template copy_submit<I>(q, &prn_size_primary_tmp, &preceeding_nonempty_primary.vals[size_primary_sub], 1);
        gpu::mgm::queue_wait(q);
        prn_size_primary = prn_size_primary_tmp;

        map_ipd_ipi.set_and_alloc(prn_size_primary, ator_persistent);

        {
            size_t group_size = 256;
            size_t group_count = 16;
            sycl::nd_range<1> range(group_count * group_size, group_size);
            q->q.parallel_for(range, functor_calc_map_ixd_ixi<I>(preceeding_nonempty_primary.vals, map_ipd_ipi.vals, nonempty_interm_primary.vals, size_primary_sub));
        }

        nonempty_interm_primary.free();
        preceeding_nonempty_primary.free();

        map_ipd_start.set_and_alloc(prn_size_primary, ator_persistent);

        map_ipd_end.set_and_alloc(prn_size_primary, ator_persistent);

        {
            size_t group_size = 256;
            size_t group_count = 4;
            sycl::nd_range<1> range(group_count * group_size, group_size);
            q->q.parallel_for(range, functor_do_map<I,I>(map_ipi_start.vals, map_ipd_start.vals, map_ipd_ipi.vals, prn_size_primary));
        }

        {
            size_t group_size = 256;
            size_t group_count = 4;
            sycl::nd_range<1> range(group_count * group_size, group_size);
            q->q.parallel_for(range, functor_do_map<I,I>(map_ipi_end.vals, map_ipd_end.vals, map_ipd_ipi.vals, prn_size_primary));
        }

        map_ipi_start.free();
        map_ipi_end.free();
    } else {
        map_ipd_start.set_and_alloc(size_primary_sub, ator_persistent);

        map_ipd_end.set_and_alloc(size_primary_sub, ator_persistent);

        gpu::mgm::copy_submit(q, map_ipi_start, map_ipd_start);
        gpu::mgm::copy_submit(q, map_ipi_end, map_ipd_end);
        
        map_ipi_start.free();
        map_ipi_end.free();
    }

    prn_size_secdary = size_secdary_sub;
    if(prune_secdary) {
        VectorDenseData_new<I> nonempty_interm_secdary;
        nonempty_interm_secdary.set_and_alloc(size_secdary_sub + 1, ator_tmp_preprocess);

        gpu::mgm::memset_submit(q, nonempty_interm_secdary.vals, nonempty_interm_secdary.size * sizeof(I), 0);

        if(prn_size_primary > 0) {
            size_t group_size = 256;
            size_t group_count = prn_size_primary;
            sycl::nd_range<1> range(group_count * group_size, group_size);
            q->q.parallel_for(range, functor_mark_nonempty_secdary<I>(map_ipd_start.vals, map_ipd_end.vals, M_src->idxs, nonempty_interm_secdary.vals, secdary_start));
        }

        VectorDenseData_new<I> preceeding_nonempty_secdary;
        preceeding_nonempty_secdary.set_and_alloc(size_secdary_sub + 1, ator_tmp_preprocess);

        auto future_object = onedpl::experimental::exclusive_scan_async(onedpl::execution::make_device_policy(q->q), nonempty_interm_secdary.vals, nonempty_interm_secdary.vals + size_secdary_sub + 1, preceeding_nonempty_secdary.vals, I{0}, std::plus<I>());
        // future_object.wait(); // no need, there is q.wait() later anyway

        I prn_size_secdary_tmp;
        gpu::mgm::template copy_submit<I>(q, &prn_size_secdary_tmp, &preceeding_nonempty_secdary.vals[size_secdary_sub], 1);
        gpu::mgm::queue_wait(q);
        prn_size_secdary = prn_size_secdary_tmp;

        map_isd_isi.set_and_alloc(prn_size_secdary, ator_persistent);

        {
            size_t group_size = 256;
            size_t group_count = 4;
            sycl::nd_range<1> range(group_count * group_size, group_size);
            q->q.parallel_for(range, functor_calc_map_ixd_ixi<I>(preceeding_nonempty_secdary.vals, map_isd_isi.vals, nonempty_interm_secdary.vals, size_secdary_sub));
        }

        nonempty_interm_secdary.free();
        preceeding_nonempty_secdary.free();

        map_isi_isd.set_and_alloc(size_secdary_sub, ator_persistent);

        {
            size_t group_size = 256;
            size_t group_count = 4;
            sycl::nd_range<1> range(group_count * group_size, group_size);
            q->q.parallel_for(range, functor_inverse_map<I>(map_isd_isi.vals, map_isi_isd.vals, prn_size_secdary));
        }
    }

    dst_ptrs.set_and_alloc(prn_size_primary + 1, ator_persistent);

    {
        size_t group_size = 256;
        size_t group_count = 4;
        sycl::nd_range<1> range(group_count * group_size, group_size);
        q->q.parallel_for(range, functor_calc_nnz_per_prim<I>(map_ipd_start.vals, map_ipd_end.vals, dst_ptrs.vals, prn_size_primary));
    }

    auto future_object = onedpl::experimental::exclusive_scan_async(onedpl::execution::make_device_policy(q->q), dst_ptrs.vals, dst_ptrs.vals + prn_size_primary + 1, dst_ptrs.vals, I{0}, std::plus<I>());
    // future_object.wait(); // no need, there is q.wait() later anyway

    I dst_nnz_tmp;
    gpu::mgm::template copy_submit<I>(q, &dst_nnz_tmp, &dst_ptrs.vals[prn_size_primary], 1);
    gpu::mgm::queue_wait(q);
    dst_nnz = dst_nnz_tmp;

    wss_tmp_perform = 0;
}



template<typename T, typename I>
void w_oneapi_submatrix_dcsx_dcsx_prune<T,I>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * /*ator_tmp_perform*/)
{
    gpu::mgm::template copy_submit<I>(q, M_dst->ptrs, dst_ptrs.vals, prn_size_primary + 1);

    if(prn_size_primary > 0) {
        size_t group_size = 256;
        size_t group_count = prn_size_primary;
        sycl::nd_range<1> range(group_count * group_size, group_size);
        if( prune_secdary) q->q.parallel_for(range, functor_calc_dst_idxs_vals<T,I, true>(map_ipd_start.vals, map_ipd_end.vals, prune_secdary ? map_isi_isd.vals : nullptr, M_src->idxs, M_src->vals, M_dst->ptrs, M_dst->idxs, M_dst->vals, primary_start, secdary_start));
        if(!prune_secdary) q->q.parallel_for(range, functor_calc_dst_idxs_vals<T,I,false>(map_ipd_start.vals, map_ipd_end.vals, prune_secdary ? map_isi_isd.vals : nullptr, M_src->idxs, M_src->vals, M_dst->ptrs, M_dst->idxs, M_dst->vals, primary_start, secdary_start));
    }
}



#define INSTANTIATE_T_I(T,I) \
template class w_oneapi_submatrix_dcsx_dcsx_prune<T,I>;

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
