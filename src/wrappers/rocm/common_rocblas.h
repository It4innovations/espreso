
#ifndef SRC_WRAPPERS_ROCM_COMMON_ROCBLAS_H
#define SRC_WRAPPERS_ROCM_COMMON_ROCBLAS_H

#include <rocblas/rocblas.h>
#include <mutex>

#include "math/primitives_new/allocator_new.h"
#include "wrappers/rocm/common_rocm_mgm.h"
#include "esinfo/eslog.hpp"
#include "basis/utilities/utils.h"



#ifndef CHECK
#define CHECK(status) do { _check((status), __FILE__, __LINE__); } while(false)
#endif
inline void _check(rocblas_status status, const char *file, int line)
{
    if (status != rocblas_status_success && status != rocblas_status_size_unchanged && status != rocblas_status_size_increased) {
        espreso::eslog::error("rocBLAS Error %d. In file '%s' on line %d\n", status, file, line);
    }
}



template<typename T> struct cpp_to_rocblas_type { using type = T; };
template<> struct cpp_to_rocblas_type<std::complex<float>> { using type = rocblas_float_complex; };
template<> struct cpp_to_rocblas_type<std::complex<double>> { using type = rocblas_double_complex; };
template<typename T> using cpp_to_rocblas_type_t = typename cpp_to_rocblas_type<T>::type;



namespace espreso {
namespace gpu {
namespace dnblas {

    struct _handle
    {
        rocblas_handle h;
        std::mutex mtx;
    };

    template<typename F>
    size_t rocblas_query(gpu::dnblas::handle & h, gpu::mgm::queue & q, F f)
    {
        std::unique_lock<std::mutex> lock(h->mtx);

        size_t wss = 0;
        CHECK(rocblas_set_stream(h->h, q->stream));
        CHECK(rocblas_start_device_memory_size_query(h->h));
        f();
        CHECK(rocblas_stop_device_memory_size_query(h->h, &wss));
        wss = utils::round_up(wss, gpu::mgm::get_natural_pitch_align());
        return wss;
    }

    template<typename F>
    void rocblas_launch(gpu::dnblas::handle & h, gpu::mgm::queue & q, AllocatorSinglePointer_new * ator, F f)
    {
        std::unique_lock<std::mutex> lock(h->mtx);

        CHECK(rocblas_set_stream(h->h, q->stream));
        CHECK(rocblas_set_workspace(h->h, ator->get_pointer(), ator->get_capacity()));
        f();
        CHECK(rocblas_set_workspace(h->h, nullptr, 0));
    }

}
}
}



#endif /* SRC_WRAPPERS_ROCM_COMMON_ROCBLAS_H */
