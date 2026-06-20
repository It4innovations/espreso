
#ifndef SRC_GPU_OPERATIONS_SCAN_DVEC_DVEC_H
#define SRC_GPU_OPERATIONS_SCAN_DVEC_DVEC_H

#include "math/primitives_new.h"
#include "math/primitives_new/allocator_new.h"
#include "gpu/gpu_management.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
class scan_dvec_dvec
{
    // in-place allowed
protected:
    scan_dvec_dvec() = default;
public:
    scan_dvec_dvec(const scan_dvec_dvec &) = delete;
    scan_dvec_dvec(scan_dvec_dvec &&) = delete;
    scan_dvec_dvec & operator=(const scan_dvec_dvec &) = delete;
    scan_dvec_dvec & operator=(scan_dvec_dvec &&) = delete;
    virtual ~scan_dvec_dvec() = default;
public:
    static std::unique_ptr<scan_dvec_dvec<T>> make();
public:
    void set_vector_src(VectorDenseView_new<T> * src_);
    void set_vector_dst(VectorDenseView_new<T> * dst_);
    void set_operation(char op_);
    void set_mode(char mode_);
    void preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess);
    size_t get_wss_tmp_perform();
    void perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform);
    static void submit_all(gpu::mgm::queue q, VectorDenseView_new<T> * src, VectorDenseView_new<T> * dst, char op, char mode, Allocator_new * ator_tmp);
protected:
    VectorDenseView_new<T> * src = nullptr;
    VectorDenseView_new<T> * dst = nullptr;
    char op = '_';
    char mode = '_'; // inclusive/exclusive
    bool called_preprocess = false;
    size_t wss_tmp_perform = 0;
protected:
    virtual void internal_preprocess_submit(gpu::mgm::queue & /*q*/, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/) { eslog::error("missing override method in derived type\n"); };
    virtual void internal_perform_submit(gpu::mgm::queue & /*q*/, AllocatorSinglePointer_new * /*ator_tmp_perform*/) { eslog::error("missing override method in derived type\n"); }
};



}
}
}

#endif /* SRC_GPU_OPERATIONS_SCAN_DVEC_DVEC_H */
