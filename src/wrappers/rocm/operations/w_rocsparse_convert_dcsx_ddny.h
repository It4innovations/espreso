
#ifndef SRC_WRAPPERS_ROCM_OPERATIONS_W_ROCSPARSE_CONVERT_DCSX_DDNY_H
#define SRC_WRAPPERS_ROCM_OPERATIONS_W_ROCSPARSE_CONVERT_DCSX_DDNY_H

#include "gpu/operations/convert_dcsx_ddny.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_ROCM



struct w_rocsparse_convert_dcsx_ddny_data;

template<typename T, typename I>
class w_rocsparse_convert_dcsx_ddny : public convert_dcsx_ddny<T,I>
{
public:
    w_rocsparse_convert_dcsx_ddny();
    virtual ~w_rocsparse_convert_dcsx_ddny();
protected:
    using convert_dcsx_ddny<T,I>::handle_spblas;
    using convert_dcsx_ddny<T,I>::M_src;
    using convert_dcsx_ddny<T,I>::M_dst;
    using convert_dcsx_ddny<T,I>::wss_tmp_perform;
protected:
    void internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess) override;
    void internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform) override;
private:
    std::unique_ptr<w_rocsparse_convert_dcsx_ddny_data> data;
};



#else



template<typename T, typename I>
class w_rocsparse_convert_dcsx_ddny : public convert_dcsx_ddny<T,I>
{
public:
    w_rocsparse_convert_dcsx_ddny() { eslog::error("rocm wrapper is not available\n"); }
    virtual ~w_rocsparse_convert_dcsx_ddny() = default;
};



#endif



}
}
}

#endif /* SRC_WRAPPERS_ROCM_OPERATIONS_W_ROCSPARSE_CONVERT_DCSX_DDNY_H */
