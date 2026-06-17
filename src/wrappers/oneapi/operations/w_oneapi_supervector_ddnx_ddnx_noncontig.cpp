
#ifdef HAVE_ONEAPI

#include "wrappers/oneapi/operations/w_oneapi_supervector_ddnx_ddnx_noncontig.h"

#include "wrappers/oneapi/common_oneapi_mgm.h"
#include "wrappers/oneapi/common_internal.hpp"



namespace espreso {
namespace gpu {
namespace operations {



namespace {
    template<typename T, typename I, typename OP>
    struct functor_do_supervector
    {
        T * src;
        T * dst;
        I * map;
        I src_size;
        OP op;
        functor_do_supervector(T * src_, T * dst_, I * map_, I src_size_, OP op_)
            : src(src_)
            , dst(dst_)
            , map(map_)
            , src_size(src_size_)
            , op(op_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            I idx = item.get_global_linear_id();
            I stride = item.get_global_range().size();
            for(I i_src = idx; i_src < src_size; i_src += stride) {
                I i_dst = map[i_src];
                op(dst[i_dst], src[i_src]);
            }
        }
    };
}



template<typename T, typename I>
void w_oneapi_supervector_ddnx_ddnx_noncontig<T,I>::internal_perform_submit(gpu::mgm::queue & q)
{
    if(d_vec_src->size == 0) {
        return;
    }

    if(d_map == nullptr) {
        q->q.template copy<T>(d_vec_src->vals, d_vec_dst->vals, d_vec_src->size);
    }
    if(d_map != nullptr) {
        int group_size = 256;
        int group_count_1 = 1000;
        int group_count_2 = d_vec_src->size / group_size / 4 + 1;
        int group_count = std::min(group_count_1, group_count_2);
        sycl::nd_range<1> range(group_count * group_size, group_size);
        switch(mode_val) {
            case mode::assign: {
                auto op = [] (T & dst, T src){ dst = src; };
                q->q.parallel_for(range, functor_do_supervector<T,I,decltype(op)>(d_vec_src->vals, d_vec_dst->vals, d_map->vals, d_vec_src->size, op));
                break;
            }
            case mode::accumulate: {
                auto op = [] (T & dst, T src){ dst += src; };
                q->q.parallel_for(range, functor_do_supervector<T,I,decltype(op)>(d_vec_src->vals, d_vec_dst->vals, d_map->vals, d_vec_src->size, op));
                break;
            }
            case mode::accumulate_atomic: {
                auto op = [] (T & dst, T src){ my_atomicadd(&dst, src); };
                q->q.parallel_for(range, functor_do_supervector<T,I,decltype(op)>(d_vec_src->vals, d_vec_dst->vals, d_map->vals, d_vec_src->size, op));
                break;
            }
            default: {
                eslog::error("wrong mode\n");
            }
        }
    }
}



#define INSTANTIATE_T_I(T,I) \
template class w_oneapi_supervector_ddnx_ddnx_noncontig<T,I>;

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
