
#ifndef SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONESPARSE_TRSM_DCSX_DDNY_DDNY_H
#define SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONESPARSE_TRSM_DCSX_DDNY_DDNY_H

#include "gpu/operations/trsm_dcsx_ddny_ddny.h"

#include "math/primitives_new/matrix_dense_data_new.h"
#include "math/primitives_new/allocator_new.h"
#include "gpu/operations/convert_dcsx_dcsy.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_ONEAPI



template<typename T, typename I>
class w_onesparse_trsm_dcsx_ddny_ddny : public trsm_dcsx_ddny_ddny<T,I>
{
public:
    w_onesparse_trsm_dcsx_ddny_ddny();
    virtual ~w_onesparse_trsm_dcsx_ddny_ddny();
protected:
    using trsm_dcsx_ddny_ddny<T,I>::handle_spblas;
    using trsm_dcsx_ddny_ddny<T,I>::A;
    using trsm_dcsx_ddny_ddny<T,I>::X;
    using trsm_dcsx_ddny_ddny<T,I>::B;
    using trsm_dcsx_ddny_ddny<T,I>::wss_tmp_perform;
    using trsm_dcsx_ddny_ddny<T,I>::place;
protected:
    char internal_get_native_place() override;
    void internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess) override;
    void internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform) override;
private:
    MatrixDenseData_new<T> B_tmp;
    std::unique_ptr<convert_dcsx_dcsy<T,I>> op_reorder_A;
    MatrixCsxData_new<T,I> A_tmp;
};



#else



template<typename T, typename I>
class w_onesparse_trsm_dcsx_ddny_ddny : public trsm_dcsx_ddny_ddny<T,I>
{
public:
    w_onesparse_trsm_dcsx_ddny_ddny() { eslog::error("oneapi wrapper is not available\n"); }
    virtual ~w_onesparse_trsm_dcsx_ddny_ddny() = default;
};



#endif



}
}
}

#endif /* SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONESPARSE_TRSM_DCSX_DDNY_DDNY_H */
