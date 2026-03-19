
#ifdef HAVE_ROCM

#include "wrappers/rocm/operations/w_rocblas_gemv_ddnx.h"

#include "wrappers/rocm/common_rocblas.h"
#include "wrappers/rocm/common_rocm_mgm.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
w_rocblas_gemv_ddnx<T>::w_rocblas_gemv_ddnx() {}



template<typename T>
w_rocblas_gemv_ddnx<T>::~w_rocblas_gemv_ddnx() {}



template<typename T>
void w_rocblas_gemv_ddnx<T>::internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/)
{
    wss_tmp_perform = rocblas_query(handle_dnblas, q, [&](){
        do_call(q, 'B');
    });
}



template<typename T>
void w_rocblas_gemv_ddnx<T>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    rocblas_launch(handle_dnblas, q, ator_tmp_perform, [&](){
        do_call(q, 'C');
    });
}



template<typename T>
void w_rocblas_gemv_ddnx<T>::do_call(gpu::mgm::queue & q, char /*stage*/)
{
    using U = cpp_to_rocblas_type_t<T>;
    rocblas_fill uplo = (((A->prop.uplo == 'L') == (A->order == 'C')) ? rocblas_fill_lower : rocblas_fill_upper);
    bool need_conj = (utils::is_complex<T>() && (A->order == 'R'));
    size_t n = x->size;

    if(need_conj) {
        eslog::error("not implemented, todo\n");
        // todo: create new vector x_copy, conjugate it, do hemv, then conjugate y
    }
    cublas_launch(handle_dnblas, q, ator_tmp_perform, [&](){
        if constexpr(std::is_same_v<T,float>)                CHECK(rocblas_ssymv(handle_dnblas->h, op_A, n, (U*)&alpha, (U*)A->vals, A->ld, (U*)x->vals, 1, (U*)&beta, (U*)y->vals, 1));
        if constexpr(std::is_same_v<T,double>)               CHECK(rocblas_dsymv(handle_dnblas->h, op_A, n, (U*)&alpha, (U*)A->vals, A->ld, (U*)x->vals, 1, (U*)&beta, (U*)y->vals, 1));
        if constexpr(std::is_same_v<T,std::complex<float>>)  CHECK(rocblas_chemv(handle_dnblas->h, op_A, n, (U*)&alpha, (U*)A->vals, A->ld, (U*)x->vals, 1, (U*)&beta, (U*)y->vals, 1));
        if constexpr(std::is_same_v<T,std::complex<double>>) CHECK(rocblas_zhemv(handle_dnblas->h, op_A, n, (U*)&alpha, (U*)A->vals, A->ld, (U*)x->vals, 1, (U*)&beta, (U*)y->vals, 1));
    });
    if(need_conj) {
        // todo
    }
}



#define INSTANTIATE_T(T) \
template class w_rocblas_gemv_ddnx<T>;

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
