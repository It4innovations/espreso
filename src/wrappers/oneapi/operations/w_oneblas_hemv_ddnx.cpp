
#ifdef HAVE_ONEAPI

#include "wrappers/oneapi/operations/w_oneblas_hemv_ddnx.h"

#include "wrappers/oneapi/common_oneblas.h"
#include "wrappers/oneapi/common_oneapi_mgm.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
w_oneblas_hemv_ddnx<T>::w_oneblas_hemv_ddnx() = default;



template<typename T>
w_oneblas_hemv_ddnx<T>::~w_oneblas_hemv_ddnx() = default;



template<typename T>
void w_oneblas_hemv_ddnx<T>::internal_preprocess_submit(gpu::mgm::queue & /*q*/, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/)
{
    wss_tmp_perform = 0;
}



template<typename T>
void w_oneblas_hemv_ddnx<T>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * /*ator_tmp_perform*/)
{
    onemkl::uplo uplo = ((A->prop.uplo == 'L') ? onemkl::uplo::lower : onemkl::uplo::upper);

    if constexpr(utils::is_complex<T>()) {
        if(C->order == 'R') oneblas::row_major   ::hemv(q->q, uplo, x->size, alpha, A->vals, A->ld, x->vals, 1, beta, y->vals, 1);
        if(C->order == 'C') oneblas::column_major::hemv(q->q, uplo, x->size, alpha, A->vals, A->ld, x->vals, 1, beta, y->vals, 1);
    } else {uplo
        if(C->order == 'R') oneblas::row_major   ::symv(q->q, uplo, x->size, alpha, A->vals, A->ld, x->vals, 1, beta, y->vals, 1);
        if(C->order == 'C') oneblas::column_major::symv(q->q, uplo, x->size, alpha, A->vals, A->ld, x->vals, 1, beta, y->vals, 1);
    }
}



#define INSTANTIATE_T(T) \
template class w_oneblas_hemv_ddnx<T>;

    #define INSTANTIATE \
    /* INSTANTIATE_T(float) */ \
    INSTANTIATE_T(double) \
    /* INSTANTIATE_T(std::complex<float>) */ \
    INSTANTIATE_T(std::complex<double>)

        INSTANTIATE

    #undef INSTANTIATE
#undef INSTANTIATE_T



}
}
}

#endif
