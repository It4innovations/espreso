
#ifdef HAVE_CUDA

#include "wrappers/cuda/operations/w_cublas_gemv_ddnx.h"

#include "wrappers/cuda/common_cublas.h"
#include "wrappers/cuda/common_cuda_mgm.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
w_cublas_gemv_ddnx<T>::w_cublas_gemv_ddnx() = default;



template<typename T>
w_cublas_gemv_ddnx<T>::~w_cublas_gemv_ddnx() = default;



template<typename T>
void w_cublas_gemv_ddnx<T>::internal_preprocess_submit(gpu::mgm::queue & /*q*/, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/)
{
    wss_tmp_perform = size_t{32} << 20;
}



template<typename T>
void w_cublas_gemv_ddnx<T>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    using U = cpp_to_cuda_type_t<T>;
    cublasOperation_t op_A = ((A->order == 'C') ? CUBLAS_OP_N : CUBLAS_OP_T);
    size_t m = y->size;
    size_t n = x->size;

    cublas_launch(handle_dnblas, q, ator_tmp_perform, [&](){
        if constexpr(std::is_same_v<T,float>)                CHECK(cublasSgemv(handle_dnblas->h, op_A, m, n, (U*)&alpha, (U*)A->vals, A->ld, (U*)x->vals, 1, (U*)&beta, (U*)y->vals, 1));
        if constexpr(std::is_same_v<T,double>)               CHECK(cublasDgemv(handle_dnblas->h, op_A, m, n, (U*)&alpha, (U*)A->vals, A->ld, (U*)x->vals, 1, (U*)&beta, (U*)y->vals, 1));
        if constexpr(std::is_same_v<T,std::complex<float>>)  CHECK(cublasCgemv(handle_dnblas->h, op_A, m, n, (U*)&alpha, (U*)A->vals, A->ld, (U*)x->vals, 1, (U*)&beta, (U*)y->vals, 1));
        if constexpr(std::is_same_v<T,std::complex<double>>) CHECK(cublasZgemv(handle_dnblas->h, op_A, m, n, (U*)&alpha, (U*)A->vals, A->ld, (U*)x->vals, 1, (U*)&beta, (U*)y->vals, 1));
    });
}



#define INSTANTIATE_T(T) \
template class w_cublas_gemv_ddnx<T>;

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
