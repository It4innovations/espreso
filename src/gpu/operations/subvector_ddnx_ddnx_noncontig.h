
#ifndef SRC_GPU_OPERATIONS_SUBVECTOR_DDNX_DDNX_NONCONTIG_H
#define SRC_GPU_OPERATIONS_SUBVECTOR_DDNX_DDNX_NONCONTIG_H

#include "math/primitives_new/vector_dense_view_new.h"
#include "gpu/gpu_management.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
class subvector_ddnx_ddnx_noncontig
{
protected:
    subvector_ddnx_ddnx_noncontig() = default;
public:
    subvector_ddnx_ddnx_noncontig(const subvector_ddnx_ddnx_noncontig &) = delete;
    subvector_ddnx_ddnx_noncontig(subvector_ddnx_ddnx_noncontig &&) = delete;
    subvector_ddnx_ddnx_noncontig & operator=(const subvector_ddnx_ddnx_noncontig &) = delete;
    subvector_ddnx_ddnx_noncontig & operator=(subvector_ddnx_ddnx_noncontig &&) = delete;
    virtual ~subvector_ddnx_ddnx_noncontig() = default;
public:
    static std::unique_ptr<subvector_ddnx_ddnx_noncontig<T,I>> make();
public:
    void set_vector_src(VectorDenseView_new<T> * d_vec_src_);
    void set_vector_dst(VectorDenseView_new<T> * d_vec_dst_);
    void set_map(VectorDenseView_new<I> * d_map_);
    void perform_submit(gpu::mgm::queue & q);
    static void submit_all(gpu::mgm::queue q, VectorDenseView_new<T> * d_vec_src, VectorDenseView_new<T> * d_vec_dst, VectorDenseView_new<I> * d_map);
protected:
    VectorDenseView_new<T> * d_vec_src = nullptr;
    VectorDenseView_new<T> * d_vec_dst = nullptr;
    VectorDenseView_new<I> * d_map = nullptr;
    bool called_set_map = false;
protected:
    virtual void internal_perform_submit(gpu::mgm::queue & /*q*/) { eslog::error("missing override method in derived type\n"); }
};



}
}
}

#endif /* SRC_GPU_OPERATIONS_SUBVECTOR_DDNX_DDNX_NONCONTIG_H */
