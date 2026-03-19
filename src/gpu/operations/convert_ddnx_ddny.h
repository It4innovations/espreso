
#ifndef SRC_GPU_OPERATIONS_CONVERT_DDNX_DDNY_H
#define SRC_GPU_OPERATIONS_CONVERT_DDNX_DDNY_H

#include "math/primitives_new.h"
#include "math/primitives_new/allocator_new.h"
#include "gpu/gpu_management.h"
#include "gpu/gpu_dnblas.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
class convert_ddnx_ddny
{
    // respect uplo
protected:
    convert_ddnx_ddny() = default;
public:
    convert_ddnx_ddny(const convert_ddnx_ddny &) = delete;
    convert_ddnx_ddny(convert_ddnx_ddny &&) = delete;
    convert_ddnx_ddny & operator=(const convert_ddnx_ddny &) = delete;
    convert_ddnx_ddny & operator=(convert_ddnx_ddny &&) = delete;
    virtual ~convert_ddnx_ddny() = default;
public:
    static std::unique_ptr<convert_ddnx_ddny<T>> make();
public:
    void set_handles(gpu::dnblas::handle handle_dnblas_);
    void set_matrix_src(MatrixDenseView_new<T> * M_src_);
    void set_matrix_dst(MatrixDenseView_new<T> * M_dst_);
    void preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess);
    size_t get_wss_tmp_perform();
    void perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform);
protected:
    gpu::dnblas::handle handle_dnblas;
    MatrixDenseView_new<T> * M_src = nullptr;
    MatrixDenseView_new<T> * M_dst = nullptr;
    size_t wss_tmp_perform = 0;
    bool called_set_handles = false;
    bool called_preprocess = false;
protected:
    virtual void internal_preprocess_submit(gpu::mgm::queue & /*q*/, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/) { eslog::error("missing override method in derived type\n"); }
    virtual void internal_perform_submit(gpu::mgm::queue & /*q*/, AllocatorSinglePointer_new * /*ator_tmp_perform*/) { eslog::error("missing override method in derived type\n"); }
};


    
}
}
}

#endif /* SRC_GPU_OPERATIONS_CONVERT_DDNX_DDNY_H */
