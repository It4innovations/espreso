
#include "math/math.h"
#include "math/wrappers/math.solver.h"

#ifdef HAVE_NVPL_LAPACK
#ifdef ESPRESO_USE_WRAPPER_DNSOLVER_NVPL_LAPACK

#include "nvpl_lapacke.h"

namespace espreso {

template <typename T, typename I>
DenseSolver<T, I>::DenseSolver()
{

}

template <typename T, typename I>
DenseSolver<T, I>::DenseSolver(const Matrix_Dense<T, I> &a)
{
    math::copy(this->a, a);
}

template <typename T, typename I>
DenseSolver<T, I>::DenseSolver(Matrix_Dense<T, I> &&a)
: a(std::move(a))
{

}

template <typename T, typename I>
DenseSolver<T, I>::~DenseSolver()
{

}

template <typename T, typename I>
void DenseSolver<T, I>::commit(const Matrix_Dense<T,I> &a)
{
    this->a.resize(a.nrows, a.ncols);
    math::copy(this->a, a);
}

template <typename T, typename I>
void DenseSolver<T, I>::commit(Matrix_Dense<T,I> &&a)
{
    this->a = std::move(a);
}

template <typename T, typename I>
void DenseSolver<T, I>::factorization()
{
    ipiv.resize(a.nrows);
    if constexpr(std::is_same_v<T,double>) LAPACKE_dsytrf(LAPACK_ROW_MAJOR, 'U', a.nrows, a.vals, a.ncols, ipiv.data());
    else eslog::error("not implemented\n");
}

template <typename T, typename I>
void DenseSolver<T, I>::solve(Vector_Dense<T, I> &rhs)
{
    if constexpr(std::is_same_v<T,double>) LAPACKE_dsytrs(LAPACK_ROW_MAJOR, 'U', a.nrows, 1, a.vals, a.ncols, ipiv.data(), rhs.vals, 1);
    else eslog::error("not implemented\n");
}

template <typename T, typename I>
void DenseSolver<T, I>::solve(Matrix_Dense<T, I> &rhs)
{
    if constexpr(std::is_same_v<T,double>) LAPACKE_dsytrs(LAPACK_ROW_MAJOR, 'U', a.nrows, rhs.ncols, a.vals, a.ncols, ipiv.data(), rhs.vals, rhs.ncols);
    else eslog::error("not implemented\n");
}

}

#include "math/wrappers/math.solver.inst.hpp"

#endif
#endif
