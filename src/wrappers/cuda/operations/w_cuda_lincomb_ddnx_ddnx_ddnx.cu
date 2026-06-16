
#ifdef HAVE_CUDA

#include "wrappers/cuda/operations/w_cuda_lincomb_ddnx_ddnx_ddnx.h"

#include "wrappers/cuda/common_cuda_mgm.h"
#include "wrappers/cuda/common_internal.cuh"
#include <cuComplex.h>



namespace espreso {
namespace gpu {
namespace operations {



__device__ cuDoubleComplex operator*(cuDoubleComplex l, cuDoubleComplex r)
{
    return cuCmul(l, r);
}
__device__ cuDoubleComplex operator+(cuDoubleComplex l, cuDoubleComplex r)
{
    return cuCadd(l, r);
}



template<typename U, bool doA, bool doB>
__global__
static void do_tria_popullatedfirst(U * X, size_t ld_X, U alpha, U * A, size_t ld_A, U beta, U * B, size_t ld_B, size_t size_primary, size_t size_secdary)
{
    for(size_t ip = blockIdx.x; ip < size_primary; ip += gridDim.x) {
        U * sub_X = X + ld_X * ip;
        U * sub_A = A + ld_A * ip;
        U * sub_B = B + ld_B * ip;
        for(size_t is = threadIdx.x; is <= ip; is += blockDim.x) {
            if constexpr( doA &&  doB) sub_X[is] = alpha * sub_A[is] + beta * sub_B[is];
            if constexpr( doA && !doB) sub_X[is] = alpha * sub_A[is];
            if constexpr(!doA &&  doB) sub_X[is] = beta * sub_B[is];
            if constexpr(!doA && !doB) sub_X[is] = U{0};
        }
    }
}



template<typename U, bool doA, bool doB>
__global__
static void do_tria_emptyfirst(U * X, size_t ld_X, U alpha, U * A, size_t ld_A, U beta, U * B, size_t ld_B, size_t size_primary, size_t size_secdary)
{
    for(size_t ip = blockIdx.x; ip < size_primary; ip += gridDim.x) {
        U * sub_X = X + ld_X * ip;
        U * sub_A = A + ld_A * ip;
        U * sub_B = B + ld_B * ip;
        size_t start = (ip / warpSize) * warpSize;
        for(size_t is = start + threadIdx.x; is < size_secdary; is += blockDim.x) {
            if(is >= ip) {
                if constexpr( doA &&  doB) sub_X[is] = alpha * sub_A[is] + beta * sub_B[is];
                if constexpr( doA && !doB) sub_X[is] = alpha * sub_A[is];
                if constexpr(!doA &&  doB) sub_X[is] = beta * sub_B[is];
                if constexpr(!doA && !doB) sub_X[is] = U{0};
            }
        }
    }
}



template<typename U, bool doA, bool doB>
__global__
static void do_full(U * X, size_t ld_X, U alpha, U * A, size_t ld_A, U beta, U * B, size_t ld_B, size_t size_primary, size_t size_secdary)
{
    for(size_t ip = blockIdx.x; ip < size_primary; ip += gridDim.x) {
        U * sub_X = X + ld_X * ip;
        U * sub_A = A + ld_A * ip;
        U * sub_B = B + ld_B * ip;
        for(size_t is = threadIdx.x; is < size_secdary; is += blockDim.x) {
            if constexpr( doA &&  doB) sub_X[is] = alpha * sub_A[is] + beta * sub_B[is];
            if constexpr( doA && !doB) sub_X[is] = alpha * sub_A[is];
            if constexpr(!doA &&  doB) sub_X[is] = beta * sub_B[is];
            if constexpr(!doA && !doB) sub_X[is] = U{0};
        }
    }
}



template<typename U, bool doA, bool doB>
void do_run_by_uplo(U * X, size_t ld_X, U alpha, U * A, size_t ld_A, U beta, U * B, size_t ld_B, size_t size_primary, size_t size_secdary, char uplo, char order, int tpb, int bpg, cudaStream_t stream)
{
    if(uplo != 'L' && uplo != 'U') {
        do_full<U,doA,doB><<< bpg, tpb, 0, stream >>>(X, ld_X, alpha, A, ld_A, beta, B, ld_B, size_primary, size_secdary);
        CHECK(cudaPeekAtLastError());
    } else {
        if((order == 'R') == (uplo == 'L')) {
            do_tria_popullatedfirst<U,doA,doB><<< bpg, tpb, 0, stream >>>(X, ld_X, alpha, A, ld_A, beta, B, ld_B, size_primary, size_secdary);
            CHECK(cudaPeekAtLastError());
        } else {
            do_tria_emptyfirst<U,doA,doB><<< bpg, tpb, 0, stream >>>(X, ld_X, alpha, A, ld_A, beta, B, ld_B, size_primary, size_secdary);
            CHECK(cudaPeekAtLastError());
        }
    }
}



template<typename T, bool doA, bool doB>
void do_run_by_uplo_cast(T * X, size_t ld_X, T alpha, T * A, size_t ld_A, T beta, T * B, size_t ld_B, size_t size_primary, size_t size_secdary, char uplo, char order, int tpb, int bpg, cudaStream_t stream)
{
    using U = cpp_to_cuda_type_t<T>;
    U alphaU = *reinterpret_cast<U*>(&alpha);
    U betaU = *reinterpret_cast<U*>(&beta);
    do_run_by_uplo<U,doA,doB>((U*)X, ld_X, alphaU, (U*)A, ld_A, betaU, (U*)B, ld_B, size_primary, size_secdary, uplo, order, tpb, bpg, stream);
}



template<typename T>
void w_cuda_lincomb_ddnx_ddnx_ddnx<T>::internal_perform_submit(gpu::mgm::queue & q)
{
    int tpb = 256;
    int bpg = std::min(size_t{1000}, X->get_size_primary() / 4 + 1);

    if(alpha != T{0} && beta != T{0}) do_run_by_uplo_cast<T,true ,true >(X->vals, X->ld, alpha, A->vals, A->ld, beta, B->vals, B->ld, X->get_size_primary(), X->get_size_secdary(), X->prop.uplo, X->order, tpb, bpg, q->stream);
    if(alpha == T{0} && beta != T{0}) do_run_by_uplo_cast<T,false,true >(X->vals, X->ld,  T{0}, nullptr,     0, beta, B->vals, B->ld, X->get_size_primary(), X->get_size_secdary(), X->prop.uplo, X->order, tpb, bpg, q->stream);
    if(alpha != T{0} && beta == T{0}) do_run_by_uplo_cast<T,true ,false>(X->vals, X->ld, alpha, A->vals, A->ld, T{0}, nullptr,     0, X->get_size_primary(), X->get_size_secdary(), X->prop.uplo, X->order, tpb, bpg, q->stream);
    if(alpha == T{0} && beta == T{0}) do_run_by_uplo_cast<T,false,false>(X->vals, X->ld,  T{0}, nullptr,     0, T{0}, nullptr,     0, X->get_size_primary(), X->get_size_secdary(), X->prop.uplo, X->order, tpb, bpg, q->stream);
}



#define INSTANTIATE_T_I(T,I) \
template class w_cuda_lincomb_ddnx_ddnx_ddnx<T>;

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
