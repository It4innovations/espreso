
#ifndef SRC_GPU_OPERATIONS_TRSM_DCSX_DDNY_DDNY_H
#define SRC_GPU_OPERATIONS_TRSM_DCSX_DDNY_DDNY_H

#include "math/primitives_new/allocator_new.h"
#include "math/primitives_new/matrix_csx_view_new.h"
#include "math/primitives_new/matrix_dense_view_new.h"
#include "gpu/gpu_management.h"
#include "gpu/gpu_spblas.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
class trsm_dcsx_ddny_ddny
{
    // solve A * X = B
    // support in-place, where X=B
protected:
    trsm_dcsx_ddny_ddny() = default;
public:
    trsm_dcsx_ddny_ddny(const trsm_dcsx_ddny_ddny &) = delete;
    trsm_dcsx_ddny_ddny(trsm_dcsx_ddny_ddny &&) = delete;
    trsm_dcsx_ddny_ddny & operator=(const trsm_dcsx_ddny_ddny &) = delete;
    trsm_dcsx_ddny_ddny & operator=(trsm_dcsx_ddny_ddny &&) = delete;
    virtual ~trsm_dcsx_ddny_ddny() = default;
public:
    static std::unique_ptr<trsm_dcsx_ddny_ddny<T,I>> make();
public:
    char get_native_place();
    void set_handles(gpu::spblas::handle handle_spblas_);
    void set_matrix_A(MatrixCsxView_new<T,I> * A_);
    void set_matrix_X(MatrixDenseView_new<T> * X_);
    void set_matrix_B(MatrixDenseView_new<T> * B_);
    void preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess);
    size_t get_wss_tmp_perform();
    void perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform);
protected:
    gpu::spblas::handle handle_spblas;
    MatrixCsxView_new<T,I> * A = nullptr;
    MatrixDenseView_new<T> * X = nullptr;
    MatrixDenseView_new<T> * B = nullptr;
    size_t wss_tmp_perform = 0;
    char place = '_';
    bool called_set_handles = false;
    bool called_preprocess = false;
protected:
    virtual char internal_get_native_place() { eslog::error("missing override method in derived type\n"); }
    virtual void internal_preprocess_submit(gpu::mgm::queue & /*q*/, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/) { eslog::error("missing override method in derived type\n"); }
    virtual void internal_perform_submit(gpu::mgm::queue & /*q*/, AllocatorSinglePointer_new * /*ator_tmp_perform*/) { eslog::error("missing override method in derived type\n"); }
};



}
}
}

#endif /* SRC_GPU_OPERATIONS_TRSM_DCSX_DDNY_DDNY_H */
