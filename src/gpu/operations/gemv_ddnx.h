
#ifndef SRC_GPU_OPERATIONS_GEMV_DDNX_H
#define SRC_GPU_OPERATIONS_GEMV_DDNX_H

#include "math/primitives_new.h"
#include "math/primitives_new/allocator_new.h"
#include "gpu/gpu_management.h"
#include "gpu/gpu_dnblas.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
class gemv_ddnx
{
    // C = alpha * A * x + beta * y
protected:
    gemv_ddnx() = default;
public:
    gemv_ddnx(const gemv_ddnx &) = delete;
    gemv_ddnx(gemv_ddnx &&) = delete;
    gemv_ddnx & operator=(const gemv_ddnx &) = delete;
    gemv_ddnx & operator=(gemv_ddnx &&) = delete;
    virtual ~gemv_ddnx() = default;
public:
    static std::unique_ptr<gemv_ddnx<T>> make();
public:
    void set_handles(gpu::dnblas::handle dnblas_handle_);
    void set_matrix_A(MatrixDenseView_new<T> * A_);
    void set_vector_x(VectorDenseView_new<T> * x_);
    void set_vector_y(VectorDenseView_new<T> * y_);
    void set_coefficients(T alpha_, T beta_);
    void preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess);
    size_t get_wss_tmp_perform();
    void perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform);
protected:
    gpu::dnblas::handle handle_dnblas;
    MatrixDenseView_new<T> * A = nullptr;
    VectorDenseView_new<T> * x = nullptr;
    VectorDenseView_new<T> * y = nullptr;
    size_t wss_tmp_perform = 0;
    T alpha = T{1};
    T beta = T{0};
    bool called_set_handles = false;
    bool called_preprocess = false;
protected:
    virtual void internal_preprocess_submit(gpu::mgm::queue & /*q*/, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/) { eslog::error("missing override method in derived type\n"); }
    virtual void internal_perform_submit(gpu::mgm::queue & /*q*/, AllocatorSinglePointer_new * /*ator_tmp_perform*/) { eslog::error("missing override method in derived type\n"); }
};



}
}
}

#endif /* SRC_GPU_OPERATIONS_GEMV_DDNX_H */
