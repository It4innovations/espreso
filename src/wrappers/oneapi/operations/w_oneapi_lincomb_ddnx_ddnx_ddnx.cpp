
#ifdef HAVE_ONEAPI

#include "wrappers/oneapi/operations/w_oneapi_lincomb_ddnx_ddnx_ddnx.h"

#include "wrappers/oneapi/common_oneapi_mgm.h"
#include "wrappers/oneapi/common_internal.hpp"



namespace espreso {
namespace gpu {
namespace operations {



namespace {
    template<typename U, bool doA, bool doB>
    struct functor_do_tria_popullatedfirst
    {
        U * X;
        size_t ld_X;
        U alpha;
        U * A;
        size_t ld_A;
        U beta;
        U * B;
        size_t ld_B;
        size_t size_primary;
        size_t size_secdary;
        functor_do_tria_popullatedfirst(U * X_, size_t ld_X_, U alpha_, U * A_, size_t ld_A_, U beta_, U * B_, size_t ld_B_, size_t size_primary_, size_t size_secdary_)
            : X(X_)
            , ld_X(ld_X_)
            , alpha(alpha_)
            , A(A_)
            , ld_A(ld_A_)
            , beta(beta_)
            , B(B_)
            , ld_B(ld_B_)
            , size_primary(size_primary_)
            , size_secdary(size_secdary_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            for(size_t ip = item.get_group_linear_id(); ip < size_primary; ip += item.get_group_range().size()) {
                U * sub_X = X + ld_X * ip;
                U * sub_A = A + ld_A * ip;
                U * sub_B = B + ld_B * ip;
                for(size_t is = item.get_local_linear_id(); is <= ip; is += item.get_local_range().size()) {
                    if constexpr( doA &&  doB) sub_X[is] = alpha * sub_A[is] + beta * sub_B[is];
                    if constexpr( doA && !doB) sub_X[is] = alpha * sub_A[is];
                    if constexpr(!doA &&  doB) sub_X[is] = beta * sub_B[is];
                    if constexpr(!doA && !doB) sub_X[is] = U{0};
                }
            }
        }
    };



    template<typename U, bool doA, bool doB>
    struct functor_do_tria_emptyfirst
    {
        U * X;
        size_t ld_X;
        U alpha;
        U * A;
        size_t ld_A;
        U beta;
        U * B;
        size_t ld_B;
        size_t size_primary;
        size_t size_secdary;
        functor_do_tria_emptyfirst(U * X_, size_t ld_X_, U alpha_, U * A_, size_t ld_A_, U beta_, U * B_, size_t ld_B_, size_t size_primary_, size_t size_secdary_)
            : X(X_)
            , ld_X(ld_X_)
            , alpha(alpha_)
            , A(A_)
            , ld_A(ld_A_)
            , beta(beta_)
            , B(B_)
            , ld_B(ld_B_)
            , size_primary(size_primary_)
            , size_secdary(size_secdary_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            for(size_t ip = item.get_group_linear_id(); ip < size_primary; ip += item.get_group_range().size()) {
                U * sub_X = X + ld_X * ip;
                U * sub_A = A + ld_A * ip;
                U * sub_B = B + ld_B * ip;
                size_t warpSize = item.get_sub_group().get_max_local_range()[0];
                size_t start = (ip / warpSize) * warpSize;
                for(size_t is = start + item.get_local_linear_id(); is < size_secdary; is += item.get_local_range().size()) {
                    if(is >= ip) {
                        if constexpr( doA &&  doB) sub_X[is] = alpha * sub_A[is] + beta * sub_B[is];
                        if constexpr( doA && !doB) sub_X[is] = alpha * sub_A[is];
                        if constexpr(!doA &&  doB) sub_X[is] = beta * sub_B[is];
                        if constexpr(!doA && !doB) sub_X[is] = U{0};
                    }
                }
            }
        }
    };



    template<typename U, bool doA, bool doB>
    struct functor_do_full
    {
        U * X;
        size_t ld_X;
        U alpha;
        U * A;
        size_t ld_A;
        U beta;
        U * B;
        size_t ld_B;
        size_t size_primary;
        size_t size_secdary;
        functor_do_full(U * X_, size_t ld_X_, U alpha_, U * A_, size_t ld_A_, U beta_, U * B_, size_t ld_B_, size_t size_primary_, size_t size_secdary_)
            : X(X_)
            , ld_X(ld_X_)
            , alpha(alpha_)
            , A(A_)
            , ld_A(ld_A_)
            , beta(beta_)
            , B(B_)
            , ld_B(ld_B_)
            , size_primary(size_primary_)
            , size_secdary(size_secdary_)
        {}
        void operator()(sycl::nd_item<1> item) const {
            for(size_t ip = item.get_group_linear_id(); ip < size_primary; ip += item.get_group_range().size()) {
                U * sub_X = X + ld_X * ip;
                U * sub_A = A + ld_A * ip;
                U * sub_B = B + ld_B * ip;
                for(size_t is = item.get_local_linear_id(); is < size_secdary; is += item.get_local_range().size()) {
                    if constexpr( doA &&  doB) sub_X[is] = alpha * sub_A[is] + beta * sub_B[is];
                    if constexpr( doA && !doB) sub_X[is] = alpha * sub_A[is];
                    if constexpr(!doA &&  doB) sub_X[is] = beta * sub_B[is];
                    if constexpr(!doA && !doB) sub_X[is] = U{0};
                }
            }
        }
    };
}



template<typename T, bool doA, bool doB>
void do_run_by_uplo(T * X, size_t ld_X, T alpha, T * A, size_t ld_A, T beta, T * B, size_t ld_B, size_t size_primary, size_t size_secdary, char uplo, char order, sycl::nd_range<1> & range, sycl::queue & q)
{
    if(uplo != 'L' && uplo != 'U') {
        q.parallel_for(range, functor_do_full<T,doA,doB>(X, ld_X, alpha, A, ld_A, beta, B, ld_B, size_primary, size_secdary));
    } else {
        if((order == 'R') == (uplo == 'L')) {
            q.parallel_for(range, functor_do_tria_popullatedfirst<T,doA,doB>(X, ld_X, alpha, A, ld_A, beta, B, ld_B, size_primary, size_secdary));
        } else {
            q.parallel_for(range, functor_do_tria_emptyfirst<T,doA,doB>(X, ld_X, alpha, A, ld_A, beta, B, ld_B, size_primary, size_secdary));
        }
    }
}



template<typename T>
void w_oneapi_lincomb_ddnx_ddnx_ddnx<T>::internal_perform_submit(gpu::mgm::queue & q)
{
    size_t group_size = 256;
    size_t group_count = std::min(size_t{1000}, X->get_size_primary() / 4 + 1);
    sycl::nd_range<1> range(group_count * group_size, group_size);

    if(alpha != T{0} && beta != T{0}) do_run_by_uplo<T,true ,true >(X->vals, X->ld, alpha, A->vals, A->ld, beta, B->vals, B->ld, X->get_size_primary(), X->get_size_secdary(), X->prop.uplo, X->order, range, q->q);
    if(alpha == T{0} && beta != T{0}) do_run_by_uplo<T,false,true >(X->vals, X->ld,  T{0}, nullptr,     0, beta, B->vals, B->ld, X->get_size_primary(), X->get_size_secdary(), X->prop.uplo, X->order, range, q->q);
    if(alpha != T{0} && beta == T{0}) do_run_by_uplo<T,true ,false>(X->vals, X->ld, alpha, A->vals, A->ld, T{0}, nullptr,     0, X->get_size_primary(), X->get_size_secdary(), X->prop.uplo, X->order, range, q->q);
    if(alpha == T{0} && beta == T{0}) do_run_by_uplo<T,false,false>(X->vals, X->ld,  T{0}, nullptr,     0, T{0}, nullptr,     0, X->get_size_primary(), X->get_size_secdary(), X->prop.uplo, X->order, range, q->q);
}



#define INSTANTIATE_T_I(T,I) \
template class w_oneapi_lincomb_ddnx_ddnx_ddnx<T>;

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
