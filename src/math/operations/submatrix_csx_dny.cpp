
#include "math/operations/submatrix_csx_dny.h"

#include "math/primitives_new/allocator_new.h"
#include "math/operations/fill_dnx.h"
#include "basis/utilities/stacktimer.h"



namespace espreso {
namespace math {
namespace operations {



template<typename T, typename I>
void submatrix_csx_dny<T,I>::set_matrix_src(MatrixCsxView_new<T,I> * M_src_)
{
    if(M_src != nullptr) eslog::error("M_src is already set\n");

    M_src = M_src_;
}



template<typename T, typename I>
void submatrix_csx_dny<T,I>::set_matrix_dst(MatrixDenseView_new<T> * M_dst_)
{
    if(M_dst != nullptr) eslog::error("M_dst is already set\n");

    M_dst = M_dst_;
}



template<typename T, typename I>
void submatrix_csx_dny<T,I>::set_bounds(size_t row_start_, size_t row_end_, size_t col_start_, size_t col_end_)
{
    if(called_set_bounds) eslog::error("bounds are already set\n");

    row_start = row_start_;
    row_end   = row_end_;
    col_start = col_start_;
    col_end   = col_end_;

    called_set_bounds = true;
}



template<typename T, typename I>
void submatrix_csx_dny<T,I>::preprocess()
{
    stacktimer::push("submatrix_csx_dny::preprocess");

    if(called_preprocess) eslog::error("preprocess has already been called\n");
    if(M_src == nullptr) eslog::error("M_src is not set\n");
    if(!called_set_bounds) eslog::error("bounds are not set\n");
    if(row_end < row_start) eslog::error("swapped row bounds\n");
    if(col_end < col_start) eslog::error("swapped col bounds\n");
    if(row_end > M_src->nrows) eslog::error("row bounds out of matrix\n");
    if(col_end > M_src->ncols) eslog::error("col bounds out of matrix\n");

    size_t primary_start = ((M_src->order == 'R') ? row_start : col_start);
    size_t primary_end   = ((M_src->order == 'R') ? row_end   : col_end  );
    size_t secdary_start = ((M_src->order == 'R') ? col_start : row_start);
    size_t secdary_end   = ((M_src->order == 'R') ? col_end   : row_end  );

    size_t size_primary_sub = primary_end - primary_start;
    // size_t size_secdary_sub = secdary_end - secdary_start;

    map_ipi_start.set(size_primary_sub, AllocatorCPU_new::get_singleton());
    map_ipi_end.set(size_primary_sub, AllocatorCPU_new::get_singleton());
    map_ipi_start.alloc();
    map_ipi_end.alloc();

    for(size_t ips = primary_start; ips < primary_end; ips++) {
        I start = M_src->ptrs[ips];
        I end = M_src->ptrs[ips+1];
        I ipi = ips - primary_start;

        I * left = std::lower_bound(M_src->idxs + start, M_src->idxs + end, secdary_start);
        I * right = std::lower_bound(left, M_src->idxs + end, secdary_end);
        map_ipi_start.vals[ipi] = (I)(left - M_src->idxs);
        map_ipi_end.vals[ipi] = (I)(right - M_src->idxs);
    }

    called_preprocess = true;

    stacktimer::pop();
}



template<typename T, typename I>
void submatrix_csx_dny<T,I>::perform_zerofill()
{
    stacktimer::push("submatrix_csx_dny::perform_zerofill");

    if(!called_preprocess) eslog::error("preprocess has not been called\n");
    if(M_dst == nullptr) eslog::error("M_dst is not set\n");
    if(M_dst->nrows != (row_end - row_start) || M_dst->ncols != (col_end - col_start)) eslog::error("wrong M_dst size\n");

    fill_dnx<T>::do_all(M_dst, T{0});

    stacktimer::pop();
}



template<typename T, typename I>
void submatrix_csx_dny<T,I>::perform_copyvals()
{
    stacktimer::push("submatrix_csx_dny::perform");

    if(!called_preprocess) eslog::error("preprocess has not been called\n");
    if(M_dst == nullptr) eslog::error("M_dst is not set\n");
    if(M_dst->nrows != (row_end - row_start) || M_dst->ncols != (col_end - col_start)) eslog::error("wrong M_dst size\n");

    if(M_src->order == M_dst->order) perform_copyvals_internal<true>();
    if(M_src->order != M_dst->order) perform_copyvals_internal<false>();

    stacktimer::pop();
}



template<typename T, typename I>
void submatrix_csx_dny<T,I>::perform_all()
{
    perform_zerofill();
    perform_copyvals();
}



template<typename T, typename I>
template<bool equal_order>
void submatrix_csx_dny<T,I>::perform_copyvals_internal()
{
    size_t size_primary_sub = map_ipi_start.size;
    size_t secdary_start = ((M_src->order == 'R') ? col_start : row_start);

    for(size_t ipi = 0; ipi < size_primary_sub; ipi++) {
        I start = map_ipi_start.vals[ipi];
        I end = map_ipi_end.vals[ipi];
        for(I i = start; i < end; i++) {
            I iss = M_src->idxs[i];
            T val = M_src->vals[i];
            I isi = iss - secdary_start;
            I ipd;
            I isd;
            if constexpr(equal_order) {
                ipd = ipi;
                isd = isi;
            } else {
                ipd = isi;
                isd = ipi;
            }
            M_dst->vals[ipd * M_dst->ld + isd] = val;
        }
    }
}



#define INSTANTIATE_T_I(T,I) \
template class submatrix_csx_dny<T,I>;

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
