
#ifndef SRC_GPU_OPERATIONS_CONVERT_DCSX_DCSY_H
#define SRC_GPU_OPERATIONS_CONVERT_DCSX_DCSY_H

#include "math/primitives_new.h"
#include "math/primitives_new/allocator_new.h"
#include "gpu/gpu_management.h"
#include "gpu/gpu_spblas.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
class convert_dcsx_dcsy
{
    // does not respect uplo and diag
protected:
    convert_dcsx_dcsy() = default;
public:
    convert_dcsx_dcsy(const convert_dcsx_dcsy &) = delete;
    convert_dcsx_dcsy(convert_dcsx_dcsy &&) = delete;
    convert_dcsx_dcsy & operator=(const convert_dcsx_dcsy &) = delete;
    convert_dcsx_dcsy & operator=(convert_dcsx_dcsy &&) = delete;
    virtual ~convert_dcsx_dcsy() = default;
public:
    static std::unique_ptr<convert_dcsx_dcsy<T,I>> make();
public:
    void set_matrix_src(MatrixCsxView_new<T,I> * M_src_);
    void set_matrix_dst(MatrixCsxView_new<T,I> * M_dst_);
    void preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess);
    size_t get_wss_tmp_perform();
    void perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform);
protected:
    MatrixCsxView_new<T,I> * M_src = nullptr;
    MatrixCsxView_new<T,I> * M_dst = nullptr;
    size_t wss_tmp_perform = 0;
    bool called_preprocess = false;
protected:
    virtual void internal_preprocess_submit(gpu::mgm::queue & /*q*/, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/) { eslog::error("missing override method in derived type\n"); }
    virtual void internal_perform_submit(gpu::mgm::queue & /*q*/, AllocatorSinglePointer_new * /*ator_tmp_perform*/) { eslog::error("missing override method in derived type\n"); }

};



}
}
}



#endif /* SRC_GPU_OPERATIONS_CONVERT_CSXSRC_GPU_OPERATIONS_CONVERT_DCSX_DCSY_H_DNY_H */
