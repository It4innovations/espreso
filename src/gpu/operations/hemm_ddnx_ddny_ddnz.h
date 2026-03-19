
#ifndef SRC_GPU_OPERATIONS_HEMM_DDNX_DDNY_DDNZ_H
#define SRC_GPU_OPERATIONS_HEMM_DDNX_DDNY_DDNZ_H

#include "math/primitives_new.h"
#include "math/primitives_new/allocator_new.h"
#include "gpu/gpu_management.h"
#include "gpu/gpu_dnblas.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
class hemm_ddnx_ddny_ddnz
{
    // C = alpha * A * B + beta * C
protected:
    hemm_ddnx_ddny_ddnz() = default;
public:
    hemm_ddnx_ddny_ddnz(const hemm_ddnx_ddny_ddnz &) = delete;
    hemm_ddnx_ddny_ddnz(hemm_ddnx_ddny_ddnz &&) = delete;
    hemm_ddnx_ddny_ddnz & operator=(const hemm_ddnx_ddny_ddnz &) = delete;
    hemm_ddnx_ddny_ddnz & operator=(hemm_ddnx_ddny_ddnz &&) = delete;
    virtual ~hemm_ddnx_ddny_ddnz() = default;
public:
    static std::unique_ptr<hemm_ddnx_ddny_ddnz<T>> make();
public:
    void set_handles(gpu::dnblas::handle dnblas_handle_);
    void set_matrix_A(MatrixDenseView_new<T> * A_);
    void set_matrix_B(MatrixDenseView_new<T> * B_);
    void set_matrix_C(MatrixDenseView_new<T> * C_);
    void set_coefficients(T alpha_, T beta_);
    void preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess);
    size_t get_wss_tmp_perform();
    void perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform);
protected:
    gpu::dnblas::handle handle_dnblas;
    MatrixDenseView_new<T> * A = nullptr;
    MatrixDenseView_new<T> * B = nullptr;
    MatrixDenseView_new<T> * C = nullptr;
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

#endif /* SRC_GPU_OPERATIONS_HEMM_DDNX_DDNY_DDNZ_H */
