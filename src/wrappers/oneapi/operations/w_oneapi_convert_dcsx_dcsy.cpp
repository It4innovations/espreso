
#ifdef HAVE_ONEAPI

#include "wrappers/oneapi/operations/w_oneapi_convert_dcsx_dcsy.h"

#include "wrappers/oneapi/common_oneapi_mgm.h"
#include "wrappers/oneapi/common_onesparse.h"

#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-local-typedef"
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
#include <oneapi/dpl/execution>
#pragma clang diagnostic pop
#include <oneapi/dpl/async>
namespace onedpl = oneapi::dpl;



namespace espreso {
namespace gpu {
namespace operations {



namespace {
    template<typename I>
    struct functor_init_linear
    {
        I * data;
        I count;
        functor_init_linear(I * data_, I count_)
            : data(data_)
            , count(count_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            I idx = item.get_global_linear_id();
            I stride = item.get_global_range().size();
            for(I i = idx; i < count; i += stride) {
                data[i] = i;
            }
        }
    };



    template<typename I>
    struct functor_sorted_src_idxs_to_dst_ptrs
    {
        I * csr_rowptrs;
        I * ijv_rowidxs_sorted;
        I nrows;
        I nnz;
        functor_sorted_src_idxs_to_dst_ptrs(I * csr_rowptrs_, I * ijv_rowidxs_sorted_, I nrows_, I nnz_)
            : csr_rowptrs(csr_rowptrs_)
            , ijv_rowidxs_sorted(ijv_rowidxs_sorted_)
            , nrows(nrows_)
            , nnz(nnz_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            I idx = item.get_global_linear_id();
            I stride = item.get_global_range().size();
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
    };



    template<typename I>
    struct functor_src_ptrs_to_sorted_dst_idxs
    {
        I * ptrs;
        I * sorted_idxs;
        functor_src_ptrs_to_sorted_dst_idxs(I * ptrs_, I * sorted_idxs_)
            : ptrs(ptrs_)
            , sorted_idxs(sorted_idxs_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            I ip = item.get_group_linear_id();
            I start = ptrs[ip] + item.get_local_linear_id();
            I end = ptrs[ip+1];
            for(I i = start; i < end; i += item.get_local_range().size()) {
                sorted_idxs[i] = ip;
            }
        }
    };



    template<typename T, typename I>
    struct functor_permutation
    {
        T * output;
        T const * input;
        I const * map;
        I count;
        functor_permutation(T * output_, T const * input_, I const * map_, I count_)
            : output(output_)
            , input(input_)
            , map(map_)
            , count(count_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            I idx = item.get_global_linear_id();
            I stride = item.get_global_range().size();
            for(I i = idx; i < count; i += stride) {
                output[i] = input[map[i]];
            }
        }
    };



    struct comparator_zip_first
    {
        template<typename L, typename R>
        bool operator()(const L & l, const R & r) const
        {
            return std::get<0>(l) < std::get<0>(r);
        }
    };
}



template<typename I>
struct w_oneapi_convert_dcsx_dcsy_data
{
    VectorDenseData_new<I> dst_idxs_sorted;
    VectorDenseData_new<I> permutation;
    VectorDenseData_new<I> src_idxs_sorted;
    using onedpl_sort_zip_iter_t =
        decltype(dpl::make_zip_iterator(
            std::declval<I*>(),
            std::declval<I*>()));
    using onedpl_sort_future_t =
        decltype(
            onedpl::experimental::sort_async(
                std::declval<
                    decltype(
                        onedpl::execution::make_device_policy(
                            std::declval<sycl::queue&>()
                        )
                    )
                >(),
                std::declval<onedpl_sort_zip_iter_t>(),
                std::declval<onedpl_sort_zip_iter_t>(),
                comparator_zip_first{}
            )
        );
    std::optional<onedpl_sort_future_t> sort_future;
};



template<typename T, typename I>
w_oneapi_convert_dcsx_dcsy<T,I>::w_oneapi_convert_dcsx_dcsy() = default;



template<typename T, typename I>
w_oneapi_convert_dcsx_dcsy<T,I>::~w_oneapi_convert_dcsx_dcsy()
{
    if(data && data->sort_future.has_value()) {
        data->sort_future->wait();
    }
}



template<typename T, typename I>
void w_oneapi_convert_dcsx_dcsy<T,I>::internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/)
{
    data = std::make_unique<w_oneapi_convert_dcsx_dcsy_data<I>>();

    data->dst_idxs_sorted.set(M_src->nnz, gpu::mgm::get_natural_pitch_align());
    data->permutation.set(M_src->nnz, gpu::mgm::get_natural_pitch_align());
    data->src_idxs_sorted.set(M_src->nnz, gpu::mgm::get_natural_pitch_align());

    wss_tmp_perform = 0;
    wss_tmp_perform += data->dst_idxs_sorted.get_memory_impact();
    wss_tmp_perform += data->permutation.get_memory_impact();
    wss_tmp_perform += data->src_idxs_sorted.get_memory_impact();
}



template<typename T, typename I>
void w_oneapi_convert_dcsx_dcsy<T,I>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    AllocatorArena_new ator_tmp_arena(ator_tmp_perform, ator_tmp_perform->get_pointer(), ator_tmp_perform->get_capacity());

    data->dst_idxs_sorted.alloc(&ator_tmp_arena);
    data->permutation.alloc(&ator_tmp_arena);
    data->src_idxs_sorted.alloc(&ator_tmp_arena);

    int cucount = q->d->d.get_info<sycl::info::device::max_compute_units>();

    {
        size_t group_size = 256;
        size_t group_count = cucount;
        sycl::nd_range<1> range(group_count * group_size, group_size);
        q->q.parallel_for(range, functor_init_linear<I>(data->permutation.vals, M_src->nnz));
    }

    gpu::mgm::copy_submit<I>(q, data->src_idxs_sorted.vals, M_src->idxs, M_src->nnz);

    if(M_src->nnz > 1) {
        auto zip_iter_begin = dpl::make_zip_iterator(data->src_idxs_sorted.vals, data->permutation.vals);
        auto zip_iter_end = zip_iter_begin + M_src->nnz;
        
        // wait for the previous sort to finish before starting the next one. It will be finished, but for correctness, make sure.
        if(data->sort_future.has_value()) {
            data->sort_future.value().wait();
        }
        // for some reason, this still sometimes synchronizes...
        data->sort_future = onedpl::experimental::sort_async(onedpl::execution::make_device_policy(q->q), zip_iter_begin, zip_iter_end, comparator_zip_first());
    }

    {
        size_t group_size = 256;
        size_t group_count = cucount;
        sycl::nd_range<1> range(group_count * group_size, group_size);
        q->q.parallel_for(range, functor_sorted_src_idxs_to_dst_ptrs<I>(M_dst->ptrs, data->src_idxs_sorted.vals, M_dst->get_size_primary(), M_src->nnz));
    }

    if(M_src->get_size_primary() > 0) {
        size_t group_size = 256;
        size_t group_count = M_src->get_size_primary();
        sycl::nd_range<1> range(group_count * group_size, group_size);
        q->q.parallel_for(range, functor_src_ptrs_to_sorted_dst_idxs<I>(M_src->ptrs, data->dst_idxs_sorted.vals));
    }

    {
        size_t group_size = 256;
        size_t group_count = cucount;
        sycl::nd_range<1> range(group_count * group_size, group_size);
        q->q.parallel_for(range, functor_permutation<I,I>(M_dst->idxs, data->dst_idxs_sorted.vals, data->permutation.vals, M_src->nnz));
    }

    {
        size_t group_size = 256;
        size_t group_count = cucount;
        sycl::nd_range<1> range(group_count * group_size, group_size);
        q->q.parallel_for(range, functor_permutation<T,I>(M_dst->vals, M_src->vals, data->permutation.vals, M_src->nnz));
    }

    if(M_dst->nnz > 0) {
        onesparse::matrix_handle_t mat_handle;
        onesparse::init_matrix_handle(&mat_handle);
        onesparse::set_csr_data(q->q, mat_handle, M_dst->get_size_primary(), M_dst->get_size_secdary(), M_dst->nnz, onemkl::index_base::zero, M_dst->ptrs, M_dst->idxs, M_dst->vals);
        onesparse::sort_matrix(q->q, mat_handle);
        onesparse::release_matrix_handle(q->q, &mat_handle);
    }

    data->dst_idxs_sorted.free();
    data->permutation.free();
    data->src_idxs_sorted.free();
}



#define INSTANTIATE_T_I(T,I) \
template class w_oneapi_convert_dcsx_dcsy<T,I>;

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
