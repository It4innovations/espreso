
#ifdef HAVE_CUDA

#include "wrappers/cuda/operations/w_cublas_herk_ddnx_ddny.h"

#include "wrappers/cuda/common_cublas.h"
#include "wrappers/cuda/common_cuda_mgm.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
w_cublas_herk_ddnx_ddny<T>::w_cublas_herk_ddnx_ddny() = default;



template<typename T>
w_cublas_herk_ddnx_ddny<T>::~w_cublas_herk_ddnx_ddny() = default;



template<typename T>
void w_cublas_herk_ddnx_ddny<T>::internal_preprocess_submit(Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/)
{
    // https://docs.nvidia.com/cuda/cublas/index.html#cublassetworkspace
    // no manual workspace needed if I use just a single stream with this handle, which I do
    wss_tmp_perform = 0;

    if(utils::is_complex<T>()) eslog::error("complex types not yet supported in herk\n");
}



template<typename T>
void w_cublas_herk_ddnx_ddny<T>::internal_perform_submit(AllocatorSinglePointer_new * /*ator_tmp_perform*/)
{
    cublasFillMode_t uplo_C = (((C->prop.uplo == 'L') == (C->order == 'C')) ? CUBLAS_FILL_MODE_LOWER : CUBLAS_FILL_MODE_UPPER);
    cublasOperation_t trans_mode = (((mode == math::blas::herk_mode::AAh) == (A->order == 'C')) ? CUBLAS_OP_N : CUBLAS_OP_T);
    size_t n = A->nrows;
    size_t k = A->ncols;
    if(mode == math::blas::herk_mode::AhA) {
        std::swap(n, k);
    }

    using U = cpp_to_cuda_type_t<T>;

    U * A_vals = (U*)A->vals;

    if(n == 0) {
        return;
    }
    if(k == 0) { // fake pointers to they are not nullptr
        A_vals = (U*)sizeof(U);
    }

    if(utils::is_complex<T>()) eslog::error("complex types not yet supported in herk\n");
    if constexpr(std::is_same_v<T,float>)                CHECK(cublasSsyrk(handle_dnblas->h, uplo_C, trans_mode, n, k, &alpha, A_vals, A->ld, &beta, (U*)C->vals, C->ld));
    if constexpr(std::is_same_v<T,double>)               CHECK(cublasDsyrk(handle_dnblas->h, uplo_C, trans_mode, n, k, &alpha, A_vals, A->ld, &beta, (U*)C->vals, C->ld));
    if constexpr(std::is_same_v<T,std::complex<float>>)  CHECK(cublasCherk(handle_dnblas->h, uplo_C, trans_mode, n, k, &alpha, A_vals, A->ld, &beta, (U*)C->vals, C->ld));
    if constexpr(std::is_same_v<T,std::complex<double>>) CHECK(cublasZherk(handle_dnblas->h, uplo_C, trans_mode, n, k, &alpha, A_vals, A->ld, &beta, (U*)C->vals, C->ld));
}



#define INSTANTIATE_T(T) \
template class w_cublas_herk_ddnx_ddny<T>;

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
