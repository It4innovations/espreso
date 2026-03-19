
#ifndef SRC_WRAPPERS_CUDA_COMMON_CUBLAS_H
#define SRC_WRAPPERS_CUDA_COMMON_CUBLAS_H

#include <cublas_v2.h>
#include <mutex>

#include "math/primitives_new/allocator_new.h"
#include "wrappers/cuda/common_cuda_mgm.h"
#include "esinfo/eslog.hpp"



#ifndef CHECK
#define CHECK(status) do { _check((status), __FILE__, __LINE__); } while(false)
#endif
inline void _check(cublasStatus_t status, const char *file, int line)
{
    if (status != CUBLAS_STATUS_SUCCESS) {
        espreso::eslog::error("CUBLAS Error %d %s: %s. In file '%s' on line %d\n", status, cublasGetStatusName(status), cublasGetStatusString(status), file, line);
    }
}



namespace espreso {
namespace gpu {
namespace dnblas {

    struct _handle
    {
        cublasHandle_t h;
        std::mutex mtx;
    };

    template<typename F>
    void cublas_launch(gpu::dnblas::handle & h, gpu::mgm::queue & q, AllocatorSinglePointer_new * ator, F f)
    {
        std::unique_lock<std::mutex> lock(h->mtx);

        CHECK(cublasSetStream(h->h, q->stream));
        CHECK(cublasSetWorkspace(h->h, ator->get_pointer(), ator->get_capacity()));
        f();
        CHECK(cublasSetWorkspace(h->h, nullptr, 0));
    }

}
}
}



#endif /* SRC_WRAPPERS_CUDA_COMMON_CUBLAS_H */
