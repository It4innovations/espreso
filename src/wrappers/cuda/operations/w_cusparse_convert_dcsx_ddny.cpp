
#ifdef HAVE_CUDA

#include "wrappers/cuda/operations/w_cusparse_convert_dcsx_ddny.h"

#include "wrappers/cuda/common_cusparse.h"



namespace espreso {
namespace gpu {
namespace operations {



struct w_cusparse_convert_dcsx_ddny_data
{
    cusparseSpMatDescr_t descr_M_src;
    cusparseDnMatDescr_t descr_M_dst;
    cusparseSparseToDenseAlg_t alg;
    size_t wss_tmp_sp2dn = 0;
};



template<typename T, typename I>
w_cusparse_convert_dcsx_ddny<T,I>::w_cusparse_convert_dcsx_ddny() = default;



template<typename T, typename I>
w_cusparse_convert_dcsx_ddny<T,I>::~w_cusparse_convert_dcsx_ddny()
{
    if(this->called_preprocess) {
        CHECK(cusparseDestroySpMat(data->descr_M_src));
        CHECK(cusparseDestroyDnMat(data->descr_M_dst));
    }
}



template<typename T, typename I>
void w_cusparse_convert_dcsx_ddny<T,I>::internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/)
{
    data = std::make_unique<w_cusparse_convert_dcsx_ddny_data>();

    T * dummyptr_T = (T*)(sizeof(T));
    I * dummyptr_I = (I*)(sizeof(I));
    if(M_src->order == 'R') CHECK(cusparseCreateCsr(&data->descr_M_src, M_src->nrows, M_src->ncols, M_src->nnz, dummyptr_I, dummyptr_I, dummyptr_T, cusparse_index_type<I>(), cusparse_index_type<I>(), CUSPARSE_INDEX_BASE_ZERO, cusparse_data_type<T>()));
    if(M_src->order == 'C') CHECK(cusparseCreateCsc(&data->descr_M_src, M_src->nrows, M_src->ncols, M_src->nnz, dummyptr_I, dummyptr_I, dummyptr_T, cusparse_index_type<I>(), cusparse_index_type<I>(), CUSPARSE_INDEX_BASE_ZERO, cusparse_data_type<T>()));

    CHECK(cusparseCreateDnMat(&data->descr_M_dst, M_dst->nrows, M_dst->ncols, M_dst->ld, dummyptr_T, cusparse_data_type<T>(), cusparse_order(M_dst->order)));

    data->alg = CUSPARSE_SPARSETODENSE_ALG_DEFAULT;

    cusparse_launch(handle_spblas, q, [&](){
        CHECK(cusparseSparseToDense_bufferSize(handle_spblas->h, data->descr_M_src, data->descr_M_dst, data->alg, &data->wss_tmp_sp2dn));
    });

    wss_tmp_perform = utils::round_up(data->wss_tmp_sp2dn, gpu::mgm::get_natural_pitch_align());
}



template<typename T, typename I>
void w_cusparse_convert_dcsx_ddny<T,I>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    if(M_src->nrows == 0 || M_src->ncols == 0) {
        return;
    }

    if(M_src->order == 'R') CHECK(cusparseCsrSetPointers(data->descr_M_src, M_src->ptrs, M_src->idxs, M_src->vals));
    if(M_src->order == 'C') CHECK(cusparseCscSetPointers(data->descr_M_src, M_src->ptrs, M_src->idxs, M_src->vals));
    CHECK(cusparseDnMatSetValues(data->descr_M_dst, M_dst->vals));

    void * ws_tmp_sp2dn = ator_tmp_perform->alloc(data->wss_tmp_sp2dn);
    cusparse_launch(handle_spblas, q, [&](){
        CHECK(cusparseSparseToDense(handle_spblas->h, data->descr_M_src, data->descr_M_dst, data->alg, ws_tmp_sp2dn));
    });
    ator_tmp_perform->free(ws_tmp_sp2dn);
}



#define INSTANTIATE_T_I(T,I) \
template class w_cusparse_convert_dcsx_ddny<T,I>;

    #define INSTANTIATE_T(T) \
    INSTANTIATE_T_I(T,int32_t) \
    /* INSTANTIATE_T_I(T,int64_t) */

        #define INSTANTIATE \
        /* INSTANTIATE_T(float) */ \
        INSTANTIATE_T(double) \
        /* INSTANTIATE_T(std::complex<float>) */ \
        INSTANTIATE_T(std::complex<double>)

            INSTANTIATE

        #undef INSTANTIATE
    #undef INSTANTIATE_T
#undef INSTANTIATE_T_I



}
}
}

#endif
