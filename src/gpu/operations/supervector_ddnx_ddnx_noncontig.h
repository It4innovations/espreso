
#ifndef SRC_GPU_OPERATIONS_SUPERVECTOR_DDNX_DDNX_NONCONTIG_H
#define SRC_GPU_OPERATIONS_SUPERVECTOR_DDNX_DDNX_NONCONTIG_H

#include "math/primitives_new/vector_dense_view_new.h"
#include "gpu/gpu_management.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
class supervector_ddnx_ddnx_noncontig
{
public:
    enum struct mode {
        assign,
        accumulate,
        accumulate_atomic,
    };
protected:
    supervector_ddnx_ddnx_noncontig() = default;
public:
    supervector_ddnx_ddnx_noncontig(const supervector_ddnx_ddnx_noncontig &) = delete;
    supervector_ddnx_ddnx_noncontig(supervector_ddnx_ddnx_noncontig &&) = delete;
    supervector_ddnx_ddnx_noncontig & operator=(const supervector_ddnx_ddnx_noncontig &) = delete;
    supervector_ddnx_ddnx_noncontig & operator=(supervector_ddnx_ddnx_noncontig &&) = delete;
    virtual ~supervector_ddnx_ddnx_noncontig() = default;
public:
    static std::unique_ptr<supervector_ddnx_ddnx_noncontig<T,I>> make();
public:
    void set_vector_src(VectorDenseView_new<T> * d_vec_src_);
    void set_vector_dst(VectorDenseView_new<T> * d_vec_dst_);
    void set_map(VectorDenseView_new<I> * d_map_);
    void set_mode(mode mode_val_);
    void perform_submit(gpu::mgm::queue & q);
    static void submit_all(gpu::mgm::queue q, VectorDenseView_new<T> * d_vec_src, VectorDenseView_new<T> * d_vec_dst, VectorDenseView_new<I> * d_map, mode mode_val = mode::assign);
protected:
    VectorDenseView_new<T> * d_vec_src = nullptr;
    VectorDenseView_new<T> * d_vec_dst = nullptr;
    VectorDenseView_new<I> * d_map = nullptr;
    mode mode_val = mode::assign;
    bool called_set_map = false;
protected:
    virtual void internal_perform_submit(gpu::mgm::queue & /*q*/) { eslog::error("missing override method in derived type\n"); }
};



}
}
}

#endif /* SRC_GPU_OPERATIONS_SUPERVECTOR_DDNX_DDNX_NONCONTIG_H */
