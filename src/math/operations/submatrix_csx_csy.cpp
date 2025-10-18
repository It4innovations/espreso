
#include "math/operations/submatrix_csx_csy.h"

#include "math/primitives_new/allocator_new.h"
#include "basis/utilities/stacktimer.h"



namespace espreso {
namespace math {
namespace operations {



template<typename T, typename I>
void submatrix_csx_csy<T,I>::set_matrix_src(MatrixCsxView_new<T,I> * M_src_)
{
    if(M_src != nullptr) eslog::error("M_src is already set\n");

    M_src = M_src_;
}



template<typename T, typename I>
void submatrix_csx_csy<T,I>::set_matrix_dst(MatrixCsxView_new<T,I> * M_dst_)
{
    if(M_dst != nullptr) eslog::error("M_dst is already set\n");

    M_dst = M_dst_;
}



template<typename T, typename I>
void submatrix_csx_csy<T,I>::set_dst_order(char dst_order_)
{
    if(called_set_dst_order) eslog::error("dst order is already set\n");

    dst_order = dst_order_;
    same_order = (M_src->order == dst_order);

    called_set_dst_order = true;
}



template<typename T, typename I>
void submatrix_csx_csy<T,I>::set_bounds(size_t row_start_, size_t row_end_, size_t col_start_, size_t col_end_)
{
    if(called_set_bounds) eslog::error("bounds are already set\n");

    row_start = row_start_;
    row_end   = row_end_;
    col_start = col_start_;
    col_end   = col_end_;

    called_set_bounds = true;
}



template<typename T, typename I>
void submatrix_csx_csy<T,I>::preprocess()
{
    stacktimer::push("submatrix_csx_csy::preprocess");

    if(called_preprocess) eslog::error("preprocess has already been called\n");
    if(M_src == nullptr) eslog::error("M_src is not set\n");
    if(!called_set_bounds) eslog::error("bounds are not set\n");
    if(!called_set_dst_order) eslog::error("dst order is not set\n");
    if(row_end < row_start) eslog::error("swapped row bounds\n");
    if(col_end < col_start) eslog::error("swapped col bounds\n");
    if(row_end > M_src->nrows) eslog::error("row bounds out of matrix\n");
    if(col_end > M_src->ncols) eslog::error("col bounds out of matrix\n");

    I primary_start = ((M_src->order == 'R') ? row_start : col_start);
    I primary_end   = ((M_src->order == 'R') ? row_end   : col_end  );
    I secdary_start = ((M_src->order == 'R') ? col_start : row_start);
    I secdary_end   = ((M_src->order == 'R') ? col_end   : row_end  );

    I size_primary_sub = primary_end - primary_start;
    I size_secdary_sub = secdary_end - secdary_start;
    I size_primary_dst = (same_order ? size_primary_sub : size_secdary_sub);
    // I size_secdary_dst = (same_order ? size_secdary_sub : size_primary_sub);

    map_ipi_start.set(size_primary_sub, AllocatorCPU_new::get_singleton());
    map_ipi_end.set(size_primary_sub, AllocatorCPU_new::get_singleton());
    map_ipi_start.alloc();
    map_ipi_end.alloc();

    dst_ptrs.set(size_primary_dst + 1, AllocatorCPU_new::get_singleton());
    dst_ptrs.alloc();

    if(same_order) {
        dst_ptrs.vals[0] = I{0};
    }
    if(!same_order) {
        std::fill_n(dst_ptrs.vals, dst_ptrs.size, I{0});
    }

    dst_nnz = 0;
    for(I ips = primary_start; ips < primary_end; ips++) {
        I start = M_src->ptrs[ips];
        I end = M_src->ptrs[ips+1];
        I ipi = ips - primary_start;

        I * left = std::lower_bound(M_src->idxs + start, M_src->idxs + end, secdary_start);
        I * right = std::lower_bound(left, M_src->idxs + end, secdary_end);
        map_ipi_start.vals[ipi] = (I)(left - M_src->idxs);
        map_ipi_end.vals[ipi] = (I)(right - M_src->idxs);

        I nnz = (I)(right - left);
        dst_nnz += nnz;

        if(same_order) {
            I ipd = ipi;
            dst_ptrs.vals[ipd+1] = dst_nnz;
        }
        if(!same_order) {
            for(I * it = left; it != right; it++) {
                I iss = *it;
                I isi = iss - secdary_start;
                I ipd = isi;
                dst_ptrs.vals[ipd]++;
            }
        }
    }
    
    if(!same_order) {
        dst_ptrs.vals[size_primary_dst] = I{0};
        utils::exclusive_scan_n(dst_ptrs.vals, dst_ptrs.size, dst_ptrs.vals, I{0});
    }

    called_preprocess = true;

    stacktimer::pop();
}



template<typename T, typename I>
size_t submatrix_csx_csy<T,I>::get_dst_nnz()
{
    return dst_nnz;
}



template<typename T, typename I>
void submatrix_csx_csy<T,I>::perform()
{
    stacktimer::push("submatrix_csx_csy::perform");

    if(!called_preprocess) eslog::error("preprocess has not been called\n");
    if(M_dst == nullptr) eslog::error("M_dst is not set\n");
    if(M_dst->nrows != (row_end - row_start)) eslog::error("wrong M_dst nrows\n");
    if(M_dst->ncols != (col_end - col_start)) eslog::error("wrong M_dst ncols\n");
    if(M_dst->nnz != M_dst->nnz) eslog::error("wrong M_dst nnz\n");
    if(M_dst->order != dst_order) eslog::error("inconsistent dst order\n");

    I primary_start = ((M_src->order == 'R') ? row_start : col_start);
    I primary_end   = ((M_src->order == 'R') ? row_end   : col_end  );
    I secdary_start = ((M_src->order == 'R') ? col_start : row_start);
    I secdary_end   = ((M_src->order == 'R') ? col_end   : row_end  );

    I size_primary_sub = primary_end - primary_start;
    I size_secdary_sub = secdary_end - secdary_start;
    I size_primary_dst = (same_order ? size_primary_sub : size_secdary_sub);
    // I size_secdary_dst = (same_order ? size_secdary_sub : size_primary_sub);

    std::copy_n(dst_ptrs.vals, size_primary_dst + 1, M_dst->ptrs);

    if(same_order) {
        auto iss_to_isd = [secdary_start](I iss){
            I isi = iss - secdary_start;
            I isd = isi;
            return isd;
        };

        for(I ips = primary_start; ips < primary_end; ips++) {
            I ipi = ips - primary_start;
            I ipd = ipi;
            I src_start = map_ipi_start.vals[ipi];
            I src_end = map_ipi_end.vals[ipi];
            I dst_start = M_dst->ptrs[ipd];
            std::transform(M_src->idxs + src_start, M_src->idxs + src_end, M_dst->idxs + dst_start, iss_to_isd);
            std::copy(M_src->vals + src_start, M_src->vals + src_end, M_dst->vals + dst_start);
        }
    }
    if(!same_order) {
        for(I ips = primary_start; ips < primary_end; ips++) {
            I ipi = ips - primary_start;
            I isd = ipi;
            I start = map_ipi_start.vals[ipi];
            I end = map_ipi_end.vals[ipi];
            for(I i_src = start; i_src < end; i_src++) {
                I iss = M_src->idxs[i_src];
                T val = M_src->vals[i_src];
                I isi = iss - secdary_start;
                I ipd = isi;
                I i_dst = M_dst->ptrs[ipd];
                M_dst->idxs[i_dst] = isd;
                M_dst->vals[i_dst] = val;
                M_dst->ptrs[ipd]++;
            }
        }

        std::copy_n(dst_ptrs.vals, size_primary_dst, M_dst->ptrs);
    }

    stacktimer::pop();
}



#define INSTANTIATE_T_I(T,I) \
template class submatrix_csx_csy<T,I>;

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
