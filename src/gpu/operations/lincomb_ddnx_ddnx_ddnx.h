
#ifndef SRC_GPU_OPERATIONS_LINCOMB_DDNX_DDNX_H
#define SRC_GPU_OPERATIONS_LINCOMB_DDNX_DDNX_H

#include "math/primitives_new.h"
#include "math/primitives_new/allocator_new.h"
#include "gpu/gpu_management.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
class lincomb_ddnx_ddnx_ddnx
{
    // X = alpha * A + beta * B
    // respects uplo; for full matrices might be better some blas call
    // supports in-place
    // coef==0 and matrix==nullptr allowed
    // if alpha=beta=0 and A=B=nullptr, fills X with zeros
protected:
    lincomb_ddnx_ddnx_ddnx() = default;
public:
    lincomb_ddnx_ddnx_ddnx(const lincomb_ddnx_ddnx_ddnx &) = delete;
    lincomb_ddnx_ddnx_ddnx(lincomb_ddnx_ddnx_ddnx &&) = delete;
    lincomb_ddnx_ddnx_ddnx & operator=(const lincomb_ddnx_ddnx_ddnx &) = delete;
    lincomb_ddnx_ddnx_ddnx & operator=(lincomb_ddnx_ddnx_ddnx &&) = delete;
    virtual ~lincomb_ddnx_ddnx_ddnx() = default;
public:
    static std::unique_ptr<lincomb_ddnx_ddnx_ddnx<T>> make();
public:
    void set_matrix_X(MatrixDenseView_new<T> * X_);
    void set_matrix_A(MatrixDenseView_new<T> * A_);
    void set_matrix_B(MatrixDenseView_new<T> * B_);
    void set_coefficients(T alpha_, T beta_);
    void perform_submit(gpu::mgm::queue & q);
    static void submit_all(gpu::mgm::queue & q, MatrixDenseView_new<T> * X, T alpha, MatrixDenseView_new<T> * A, T beta, MatrixDenseView_new<T> * B);
protected:
    MatrixDenseView_new<T> * X = nullptr;
    MatrixDenseView_new<T> * A = nullptr;
    MatrixDenseView_new<T> * B = nullptr;
    T alpha = T{1};
    T beta = T{1};
    size_t wss_tmp_perform = 0;
protected:
    virtual void internal_perform_submit(gpu::mgm::queue & /*q*/) { eslog::error("missing override method in derived type\n"); }
};


    
}
}
}

#endif /* SRC_GPU_OPERATIONS_LINCOMB_DDNX_DDNX_H */
