
#ifdef HAVE_CUDA

#include "wrappers/cuda/operations/w_cublas_gemm_ddnx_ddny_ddnz.h"

#include "wrappers/cuda/common_cublas.h"
#include "wrappers/cuda/common_cuda_mgm.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
w_cublas_gemm_ddnx_ddny_ddnz<T>::w_cublas_gemm_ddnx_ddny_ddnz() = default;



template<typename T>
w_cublas_gemm_ddnx_ddny_ddnz<T>::~w_cublas_gemm_ddnx_ddny_ddnz() = default;



template<typename T>
void w_cublas_gemm_ddnx_ddny_ddnz<T>::internal_preprocess_submit(gpu::mgm::queue & /*q*/, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/)
{
    wss_tmp_perform = size_t{32} << 20;
}



template<typename T>
void w_cublas_gemm_ddnx_ddny_ddnz<T>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    bool swap_a_b = (C->order == 'R');
    cublasOperation_t op_A = (((A->order == 'C') == (C->order == 'C')) ? CUBLAS_OP_N : CUBLAS_OP_T);
    cublasOperation_t op_B = (((B->order == 'C') == (C->order == 'C')) ? CUBLAS_OP_N : CUBLAS_OP_T);
    size_t m = C->nrows;
    size_t n = C->ncols;
    size_t k = A->ncols;
    if(swap_a_b) {
        std::swap(m, n);
        std::swap(op_A, op_B);
    }

    using U = cpp_to_cuda_type_t<T>;
    U * A_vals = (U*)A->vals;
    U * B_vals = (U*)B->vals;
    U * C_vals = (U*)C->vals;
    size_t A_ld = A->ld;
    size_t B_ld = B->ld;
    size_t C_ld = C->ld;
    if(swap_a_b) {
        std::swap(A_vals, B_vals);
        std::swap(A_ld, B_ld);
    }

    if(m == 0 || n == 0) {
        return;
    }
    if(k == 0) {
        // fake pointers so they are not nullptr
        A_vals = (U*)sizeof(U);
        B_vals = (U*)sizeof(U);
        // fake ld so they are not zero
        if(A_ld == 0) A_ld = 1;
        if(B_ld == 0) B_ld = 1;
    }

    cublas_launch(handle_dnblas, q, ator_tmp_perform, [&](){
        if constexpr(std::is_same_v<T,float>)                CHECK(cublasSgemm(handle_dnblas->h, op_A, op_B, m, n, k, (U*)&alpha, A_vals, A_ld, B_vals, B_ld, (U*)&beta, C_vals, C_ld));
        if constexpr(std::is_same_v<T,double>)               CHECK(cublasDgemm(handle_dnblas->h, op_A, op_B, m, n, k, (U*)&alpha, A_vals, A_ld, B_vals, B_ld, (U*)&beta, C_vals, C_ld));
        if constexpr(std::is_same_v<T,std::complex<float>>)  CHECK(cublasCgemm(handle_dnblas->h, op_A, op_B, m, n, k, (U*)&alpha, A_vals, A_ld, B_vals, B_ld, (U*)&beta, C_vals, C_ld));
        if constexpr(std::is_same_v<T,std::complex<double>>) CHECK(cublasZgemm(handle_dnblas->h, op_A, op_B, m, n, k, (U*)&alpha, A_vals, A_ld, B_vals, B_ld, (U*)&beta, C_vals, C_ld));
    });
}



#define INSTANTIATE_T(T) \
template class w_cublas_gemm_ddnx_ddny_ddnz<T>;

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
