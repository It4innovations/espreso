
#ifndef SRC_GPU_OPERATIONS_HERK_DDNX_DDNY_H
#define SRC_GPU_OPERATIONS_HERK_DDNX_DDNY_H

#include "math/primitives_new/matrix_dense_view_new.h"
#include "gpu/gpu_management.h"
#include "gpu/gpu_dnblas.h"
#include "math/wrappers/math.blas.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
class herk_ddnx_ddny
{
    // C = alpha * A * Ah + beta * C
    // C = alpha * Ah * A + beta * C
public:
    using Treal = utils::remove_complex_t<T>;
protected:
    herk_ddnx_ddny() = default;
public:
    herk_ddnx_ddny(const herk_ddnx_ddny &) = delete;
    herk_ddnx_ddny(herk_ddnx_ddny &&) = delete;
    herk_ddnx_ddny & operator=(const herk_ddnx_ddny &) = delete;
    herk_ddnx_ddny & operator=(herk_ddnx_ddny &&) = delete;
    virtual ~herk_ddnx_ddny() = default;
public:
    static std::unique_ptr<herk_ddnx_ddny<T>> make();
public:
    void set_handles(gpu::mgm::queue q_, gpu::dnblas::handle handle_dnblas_);
    void set_matrix_A(MatrixDenseView_new<T> * A_);
    void set_matrix_C(MatrixDenseView_new<T> * C_);
    void set_coefficients(Treal alpha_, Treal beta_);
    void set_mode(math::blas::herk_mode mode_);
    void preprocess_submit(Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess);
    size_t get_wss_tmp_perform();
    void perform_submit(Allocator_new * ator_tmp_perform);
    void perform_submit(AllocatorSinglePointer_new * ator_tmp_perform);
protected:
    gpu::mgm::queue q;
    gpu::dnblas::handle handle_dnblas;
    MatrixDenseView_new<T> * A = nullptr;
    MatrixDenseView_new<T> * C = nullptr;
    Treal alpha = Treal{1};
    Treal beta = Treal{0};
    math::blas::herk_mode mode;
    size_t wss_tmp_perform = 0;
    bool called_set_handles = false;
    bool called_set_mode = false;
    bool called_preprocess = false;
protected:
    virtual void internal_preprocess_submit(Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/) { eslog::error("missing override method in derived type\n"); }
    virtual void internal_perform_submit(AllocatorSinglePointer_new * /*ator_tmp_perform*/) { eslog::error("missing override method in derived type\n"); }
};



}
}
}



#endif /* SRC_GPU_OPERATIONS_HERK_DDNX_DDNY_H */
