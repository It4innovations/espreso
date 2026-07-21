
#ifdef HAVE_ONEAPI

#include "wrappers/oneapi/operations/w_oneapi_scan_dvec_dvec.h"

#include "wrappers/oneapi/common_oneapi_mgm.h"



namespace espreso {
namespace gpu {
namespace operations {

// writing my own scan, since oneDPL is impossible...



namespace {

    constexpr size_t GROUP_SIZE = 256;



    template<typename T, char InEx>
    struct functor_scan_upsweep
    {
        const T * src;
        T * dst;
        T * group_sums;
        size_t n;
        sycl::local_accessor<T,1> local_mem;
        functor_scan_upsweep(const T * src_, T * dst_, T * group_sums_, size_t n_, sycl::local_accessor<T,1> local_mem_)
            : src(src_)
            , dst(dst_)
            , group_sums(group_sums_)
            , n(n_)
            , local_mem(local_mem_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            size_t group_id = item.get_group_linear_id();
            size_t local_id = item.get_local_linear_id();
            size_t global_id = item.get_global_linear_id();

            local_mem[local_id] = (global_id < n) ? src[global_id] : T{0};
            sycl::group_barrier(item.get_group());

            for(size_t step = 1; step < GROUP_SIZE; step <<= 1) {
                T val_read = 0;
                if(local_id >= step) {
                    val_read = local_mem[local_id - step];
                }
                sycl::group_barrier(item.get_group());
                if(local_id >= step) {
                    local_mem[local_id] += val_read;
                }
                sycl::group_barrier(item.get_group());
            }

            if(group_sums != nullptr && local_id == 0) {
                group_sums[group_id] = local_mem[GROUP_SIZE - 1];
            }

            if(global_id < n) {
                if constexpr(InEx == 'I') dst[global_id] = local_mem[local_id];
                if constexpr(InEx == 'E') dst[global_id] = local_mem[local_id] - src[global_id];
            }
        }
    };



    template<typename T>
    struct functor_scan_downsweep
    {
        T * data;
        const T * group_sums;
        size_t n;
        functor_scan_downsweep(T * data_, const T * group_sums_, size_t n_)
            : data(data_)
            , group_sums(group_sums_)
            , n(n_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            size_t idx = item.get_global_linear_id();
            size_t stride = item.get_global_range().size();
            for(size_t i = idx; i < n; i += stride) {
                size_t group = i / GROUP_SIZE;
                data[i] += group_sums[group];
            }
        }
    };



    template<typename T, char InEx>
    void launch_scan_upsweep(gpu::mgm::queue & q, const T * src, T * dst, T * group_sums, size_t n)
    {
        size_t group_size = GROUP_SIZE;
        size_t group_count = utils::divide_round_up(n, group_size);
        sycl::nd_range<1> range(group_count * group_size, group_size);
        q->q.submit([&](sycl::handler & cgh){
            sycl::local_accessor<T,1> local_mem(sycl::range<1>(GROUP_SIZE), cgh);
            cgh.parallel_for(range, functor_scan_upsweep<T,InEx>(src, dst, group_sums, n, local_mem));
        });
    }



    template<typename T>
    void launch_scan_downsweep(gpu::mgm::queue & q, T * data, const T * group_sums, size_t n)
    {
        size_t group_size = GROUP_SIZE;
        size_t group_count = utils::divide_round_up(n, group_size);
        sycl::nd_range<1> range(group_count * group_size, group_size);
        q->q.parallel_for(range, functor_scan_downsweep<T>(data, group_sums, n));
    }

}



template<typename T>
w_oneapi_scan_dvec_dvec<T>::w_oneapi_scan_dvec_dvec() = default;



template<typename T>
w_oneapi_scan_dvec_dvec<T>::~w_oneapi_scan_dvec_dvec() = default;



template<typename T>
void w_oneapi_scan_dvec_dvec<T>::internal_preprocess_submit(gpu::mgm::queue & /*q*/, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/)
{
    size_t curr_size = src->size;
    while(true) {
        size_t num_groups = utils::divide_round_up(curr_size, GROUP_SIZE);
        if(num_groups <= 1) break;

        group_sumss.emplace_back();
        group_sumss.back().set(num_groups, gpu::mgm::get_natural_pitch_align());

        curr_size = num_groups;
    }

    wss_tmp_perform = 0;
    for(auto & group_sums : group_sumss) {
        wss_tmp_perform += group_sums.get_memory_impact();
    }
}



template<typename T>
void w_oneapi_scan_dvec_dvec<T>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    if(dst->size == 0) {
        return;
    }
    if(dst->size == 1) {
        if(mode == 'I') q->q.copy<T>(src->vals, dst->vals, dst->size);
        if(mode == 'E') q->q.fill<T>(dst->vals, T{0}, dst->size);
        return;
    }

    AllocatorArena_new ator_tmp_arena(ator_tmp_perform, ator_tmp_perform->get_pointer(), ator_tmp_perform->get_capacity());
    for(auto & group_sums : group_sumss) {
        group_sums.alloc(&ator_tmp_arena);
    }

    // upsweep
    for(size_t level = 0; level <= group_sumss.size(); level++) {
        T * src_vals = nullptr;
        T * dst_vals = nullptr;
        T * group_sums_vals = nullptr;
        size_t size = 0;

        if(level == 0) {
            src_vals = src->vals;
            dst_vals = dst->vals;
            size = src->size;
        } else {
            src_vals = group_sumss[level-1].vals;
            dst_vals = group_sumss[level-1].vals;
            size = group_sumss[level-1].size;
        }

        if(level == group_sumss.size()) {
            group_sums_vals = nullptr;
        } else {
            group_sums_vals = group_sumss[level].vals;
        }

        if(mode == 'E' || level > 0) {
            launch_scan_upsweep<T,'E'>(q, src_vals, dst_vals, group_sums_vals, size);
        } else {
            launch_scan_upsweep<T,'I'>(q, src_vals, dst_vals, group_sums_vals, size);
        }
    }

    // downsweep
    for(size_t level = group_sumss.size() - 1; level < group_sumss.size(); level--) {
        T * group_sums_vals = group_sumss[level].vals;
        T * vals = nullptr;
        size_t size = 0;

        if(level == 0) {
            vals = dst->vals;
            size = dst->size;
        } else {
            vals = group_sumss[level-1].vals;
            size = group_sumss[level-1].size;
        }

        launch_scan_downsweep<T>(q, vals, group_sums_vals, size);
    }

    for(auto & group_sums : group_sumss) {
        group_sums.free();
    }
}



#define INSTANTIATE_T(T) \
template class w_oneapi_scan_dvec_dvec<T>;

    #define INSTANTIATE \
    INSTANTIATE_T(int32_t)

        INSTANTIATE

    #undef INSTANTIATE
#undef INSTANTIATE_T




}
}
}



#endif
