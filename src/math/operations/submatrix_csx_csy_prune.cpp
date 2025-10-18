
#include "math/operations/submatrix_csx_csy_prune.h"

#include "math/primitives_new/allocator_new.h"
#include "basis/utilities/stacktimer.h"



namespace espreso {
namespace math {
namespace operations {

// ips = index primary source
// ipi = index primary intermediate, within the defined submatrix, primary as in source matrix
// ipp = index primary pruned, within the pruned submatrix, primary as in source matrix
// ipd = index primary destination, primary according to destination matrix
// is* = index secdary *
// if pruning is not done, ipi = ipp



template<typename T, typename I>
void submatrix_csx_csy_prune<T,I>::set_matrix_src(MatrixCsxView_new<T,I> * M_src_)
{
    if(M_src != nullptr) eslog::error("M_src is already set\n");

    M_src = M_src_;
}



template<typename T, typename I>
void submatrix_csx_csy_prune<T,I>::set_matrix_dst(MatrixCsxView_new<T,I> * M_dst_)
{
    if(M_dst != nullptr) eslog::error("M_dst is already set\n");

    M_dst = M_dst_;
}



template<typename T, typename I>
void submatrix_csx_csy_prune<T,I>::set_bounds(size_t row_start_, size_t row_end_, size_t col_start_, size_t col_end_)
{
    if(called_set_bounds) eslog::error("bounds are already set\n");

    row_start = row_start_;
    row_end   = row_end_;
    col_start = col_start_;
    col_end   = col_end_;

    called_set_bounds = true;
}



template<typename T, typename I>
void submatrix_csx_csy_prune<T,I>::set_pruning(bool prune_rows_, bool prune_cols_)
{
    if(called_set_pruning) eslog::error("pruning is already set\n");

    prune_rows = prune_rows_;
    prune_cols = prune_cols_;

    called_set_pruning = true;
}



template<typename T, typename I>
void submatrix_csx_csy_prune<T,I>::preprocess()
{
    stacktimer::push("submatrix_csx_csy_prune::preprocess");

    if(called_preprocess) eslog::error("preprocess has already been called\n");
    if(M_src == nullptr) eslog::error("M_src is not set\n");
    if(!called_set_bounds) eslog::error("bounds are not set\n");
    if(!called_set_pruning) eslog::error("pruning is not set\n");
    if(row_end < row_start) eslog::error("swapped row bounds\n");
    if(col_end < col_start) eslog::error("swapped col bounds\n");
    if(row_end > M_src->nrows) eslog::error("row bounds out of matrix\n");
    if(col_end > M_src->ncols) eslog::error("col bounds out of matrix\n");

    size_t primary_start = ((M_src->order == 'R') ? row_start : col_start);
    size_t primary_end   = ((M_src->order == 'R') ? row_end   : col_end  );
    size_t secdary_start = ((M_src->order == 'R') ? col_start : row_start);
    size_t secdary_end   = ((M_src->order == 'R') ? col_end   : row_end  );

    size_t size_primary_sub = primary_end - primary_start; // size of the submatrix
    size_t size_secdary_sub = secdary_end - secdary_start; // size of the submatrix

    prune_primary = ((M_src->order == 'R') ? prune_rows : prune_cols);
    prune_secdary = ((M_src->order == 'R') ? prune_cols : prune_rows);

    VectorDenseData_new<I> map_ipi_nnz;
    map_ipi_nnz.set(size_primary_sub, AllocatorCPU_new::get_singleton());
    map_ipi_nnz.alloc();

    VectorDenseData_new<I> map_isi_nnz;
    if(prune_secdary) {
        map_isi_nnz.set(size_secdary_sub, AllocatorCPU_new::get_singleton());
        map_isi_nnz.alloc();
        std::fill_n(map_isi_nnz.vals, map_isi_nnz.size, I{0});
    }

    VectorDenseData_new<I> map_ipi_start;
    VectorDenseData_new<I> map_ipi_end;
    map_ipi_start.set(size_primary_sub, AllocatorCPU_new::get_singleton());
    map_ipi_end.set(size_primary_sub, AllocatorCPU_new::get_singleton());
    map_ipi_start.alloc();
    map_ipi_end.alloc();

    dst_nnz = 0;
    for(size_t ips = primary_start; ips < primary_end; ips++) {
        I start = M_src->ptrs[ips];
        I end = M_src->ptrs[ips+1];
        I ipi = ips - primary_start;

        I * left = std::lower_bound(M_src->idxs + start, M_src->idxs + end, secdary_start);
        I * right = std::lower_bound(left, M_src->idxs + end, secdary_end);
        map_ipi_start.vals[ipi] = (I)(left - M_src->idxs);
        map_ipi_end.vals[ipi] = (I)(right - M_src->idxs);

        if(prune_secdary) {
            for(I * it = left; it != right; it++) {
                I iss = *it;
                I isi = iss - secdary_start;
                map_isi_nnz.vals[isi]++;
            }
        }

        I nnz = (I)(right - left);
        map_ipi_nnz.vals[ipi] = nnz;

        dst_nnz += nnz;
    }

    auto gt0 = [](I a){ return a > 0; };
    size_t size_primary_pruned = utils::count_if_n(map_ipi_nnz.vals, map_ipi_nnz.size, gt0);
    size_t size_secdary_pruned = (prune_secdary ? utils::count_if_n(map_isi_nnz.vals, map_isi_nnz.size, gt0) : -1);
    size_t size_primary_dst = (prune_primary ? size_primary_pruned : size_primary_sub);
    size_t size_secdary_dst = (prune_secdary ? size_secdary_pruned : size_secdary_sub);
    dst_nrows = ((M_src->order == 'R') ? size_primary_dst : size_secdary_dst);
    dst_ncols = ((M_src->order == 'R') ? size_secdary_dst : size_primary_dst);

    {
        map_ipp_ipi.set(size_primary_pruned, AllocatorCPU_new::get_singleton());
        map_ipp_ipi.alloc();
        size_t ipp = 0;
        for(size_t ipi = 0; ipi < size_primary_sub; ipi++) {
            if(map_ipi_nnz.vals[ipi] > 0) {
                map_ipp_ipi.vals[ipp] = ipi;
                ipp++;
            }
        }
    }

    if(prune_secdary) {
        map_isp_isi.set(size_secdary_pruned, AllocatorCPU_new::get_singleton());
        map_isp_isi.alloc();
        size_t isp = 0;
        for(size_t isi = 0; isi < size_secdary_sub; isi++) {
            if(map_isi_nnz.vals[isi] > 0) {
                map_isp_isi.vals[isp] = isi;
                isp++;
            }
        }
    }

    map_ipp_start.set(size_primary_pruned, AllocatorCPU_new::get_singleton());
    map_ipp_end.set(size_primary_pruned, AllocatorCPU_new::get_singleton());
    map_ipp_start.alloc();
    map_ipp_end.alloc();
    for(size_t ipd = 0; ipd < size_primary_pruned; ipd++) {
        I ipi = map_ipp_ipi.vals[ipd];
        map_ipp_start.vals[ipd] = map_ipi_start.vals[ipi];
        map_ipp_end.vals[ipd] = map_ipi_end.vals[ipi];
    }

    if(prune_secdary) {
        map_isi_isp.set(size_secdary_sub, AllocatorCPU_new::get_singleton());
        map_isi_isp.alloc();
        std::fill_n(map_isi_isp.vals, map_isi_isp.size, I{-1});
        for(size_t isp = 0; isp < size_secdary_pruned; isp++) {
            I isi = map_isp_isi.vals[isp];
            map_isi_isp.vals[isi] = isp;
        }
    }

    if(prune_primary) {
        dst_ptrs.set(size_primary_pruned + 1, AllocatorCPU_new::get_singleton());
        dst_ptrs.alloc();
        dst_ptrs.vals[0] = 0;
        for(size_t ipp = 0; ipp < size_primary_pruned; ipp++) {
            I start = map_ipp_start.vals[ipp];
            I end = map_ipp_end.vals[ipp];
            I nnz = end - start;
            dst_ptrs.vals[ipp+1] = dst_ptrs.vals[ipp] + nnz;
        }
    } else {
        dst_ptrs.set(size_primary_sub + 1, AllocatorCPU_new::get_singleton());
        dst_ptrs.alloc();
        dst_ptrs.vals[0] = 0;
        for(size_t ipi = 0; ipi < size_primary_sub; ipi++) {
            I start = map_ipi_start.vals[ipi];
            I end = map_ipi_end.vals[ipi];
            I nnz = end - start;
            dst_ptrs.vals[ipi+1] = dst_ptrs.vals[ipi] + nnz;
        }
    }

    called_preprocess = true;

    stacktimer::pop();
}



template<typename T, typename I>
size_t submatrix_csx_csy_prune<T,I>::get_dst_nrows()
{
    return dst_nrows;
}



template<typename T, typename I>
size_t submatrix_csx_csy_prune<T,I>::get_dst_ncols()
{
    return dst_ncols;
}



template<typename T, typename I>
size_t submatrix_csx_csy_prune<T,I>::get_dst_nnz()
{
    return dst_nnz;
}



template<typename T, typename I>
void submatrix_csx_csy_prune<T,I>::get_nonempty_rows(VectorDenseView_new<I> & nonempty_rows)
{
    if(!prune_rows) eslog::error("cannot query nonempty rows if row pruning is not enabled\n");
    if(nonempty_rows.size != dst_nrows) eslog::error("wrong output vector size\n");

    if(M_src->order == 'R') get_nonempty_primary(nonempty_rows);
    if(M_src->order == 'C') get_nonempty_secdary(nonempty_rows);
}



template<typename T, typename I>
void submatrix_csx_csy_prune<T,I>::get_nonempty_cols(VectorDenseView_new<I> & nonempty_cols)
{
    if(!prune_cols) eslog::error("cannot query nonempty cols if col pruning is not enabled\n");
    if(nonempty_cols.size != dst_ncols) eslog::error("wrong output vector size\n");

    if(M_src->order == 'R') get_nonempty_secdary(nonempty_cols);
    if(M_src->order == 'C') get_nonempty_primary(nonempty_cols);
}



template<typename T, typename I>
void submatrix_csx_csy_prune<T,I>::perform()
{
    stacktimer::push("submatrix_csx_csy_prune::perform");

    if(!called_preprocess) eslog::error("preprocess has not been called\n");
    if(M_dst == nullptr) eslog::error("M_dst is not set\n");
    if(M_dst->nrows != dst_nrows || M_dst->ncols != dst_ncols || M_dst->nnz != dst_nnz) eslog::error("wrong M_dst size\n");

    if(M_src->order != M_dst->order) eslog::error("matrices must have equal order for now\n");

    if(!prune_primary && !prune_secdary) perform_none();
    if( prune_primary && !prune_secdary) perform_primary();
    if(!prune_primary &&  prune_secdary) perform_secdary();
    if( prune_primary &&  prune_secdary) perform_both();

    stacktimer::pop();
}



template<typename T, typename I>
void submatrix_csx_csy_prune<T,I>::get_nonempty_primary(VectorDenseView_new<I> & nonempty_primary)
{
    std::copy_n(map_ipp_ipi.vals, map_ipp_ipi.size, nonempty_primary.vals);
}



template<typename T, typename I>
void submatrix_csx_csy_prune<T,I>::get_nonempty_secdary(VectorDenseView_new<I> & nonempty_secdary)
{
    std::copy_n(map_isp_isi.vals, map_isp_isi.size, nonempty_secdary.vals);
}



template<typename T, typename I>
void submatrix_csx_csy_prune<T,I>::perform_none()
{
    size_t size_primary_pruned = map_ipp_ipi.size;
    size_t secdary_start = ((M_src->order == 'R') ? col_start : row_start);

    auto iss_to_isd = [secdary_start](I iss){
        I isi = iss - secdary_start;
        I isd = isi;
        return isd;
    };

    std::copy_n(dst_ptrs.vals, dst_ptrs.size, M_dst->ptrs);

    for(size_t ipp = 0; ipp < size_primary_pruned; ipp++) {
        I ipi = map_ipp_ipi.vals[ipp];
        I src_start = map_ipp_start.vals[ipp];
        I src_end = map_ipp_end.vals[ipp];
        I dst_start = M_dst->ptrs[ipi];
        std::transform(M_src->idxs + src_start, M_src->idxs + src_end, M_dst->idxs + dst_start, iss_to_isd);
        std::copy(M_src->vals + src_start, M_src->vals + src_end, M_dst->vals + dst_start);
    }
}



template<typename T, typename I>
void submatrix_csx_csy_prune<T,I>::perform_primary()
{
    size_t size_primary_pruned = map_ipp_ipi.size;
    size_t secdary_start = ((M_src->order == 'R') ? col_start : row_start);

    auto iss_to_isd = [secdary_start](I iss){
        I isi = iss - secdary_start;
        I isd = isi;
        return isd;
    };

    std::copy_n(dst_ptrs.vals, dst_ptrs.size, M_dst->ptrs);

    for(size_t ipp = 0; ipp < size_primary_pruned; ipp++) {
        I src_start = map_ipp_start.vals[ipp];
        I src_end = map_ipp_end.vals[ipp];
        I dst_start = M_dst->ptrs[ipp];
        std::transform(M_src->idxs + src_start, M_src->idxs + src_end, M_dst->idxs + dst_start, iss_to_isd);
        std::copy(M_src->vals + src_start, M_src->vals + src_end, M_dst->vals + dst_start);
    }
}



template<typename T, typename I>
void submatrix_csx_csy_prune<T,I>::perform_secdary()
{
    size_t size_primary_pruned = map_ipp_ipi.size;
    size_t secdary_start = ((M_src->order == 'R') ? col_start : row_start);

    auto iss_to_isd = [secdary_start, &map_isi_isp=map_isi_isp](I iss){
        I isi = iss - secdary_start;
        I isp = map_isi_isp.vals[isi];
        I isd = isp;
        return isd;
    };

    std::copy_n(dst_ptrs.vals, dst_ptrs.size, M_dst->ptrs);

    for(size_t ipp = 0; ipp < size_primary_pruned; ipp++) {
        I ipi = map_ipp_ipi.vals[ipp];
        I src_start = map_ipp_start.vals[ipp];
        I src_end = map_ipp_end.vals[ipp];
        I dst_start = M_dst->ptrs[ipi];
        std::transform(M_src->idxs + src_start, M_src->idxs + src_end, M_dst->idxs + dst_start, iss_to_isd);
        std::copy(M_src->vals + src_start, M_src->vals + src_end, M_dst->vals + dst_start);
    }
}



template<typename T, typename I>
void submatrix_csx_csy_prune<T,I>::perform_both()
{
    size_t size_primary_pruned = map_ipp_ipi.size;
    size_t secdary_start = ((M_src->order == 'R') ? col_start : row_start);

    auto iss_to_isd = [secdary_start, &map_isi_isp=map_isi_isp](I iss){
        I isi = iss - secdary_start;
        I isp = map_isi_isp.vals[isi];
        I isd = isp;
        return isd;
    };

    std::copy_n(dst_ptrs.vals, dst_ptrs.size, M_dst->ptrs);

    for(size_t ipp = 0; ipp < size_primary_pruned; ipp++) {
        I src_start = map_ipp_start.vals[ipp];
        I src_end = map_ipp_end.vals[ipp];
        I dst_start = M_dst->ptrs[ipp];
        std::transform(M_src->idxs + src_start, M_src->idxs + src_end, M_dst->idxs + dst_start, iss_to_isd);
        std::copy(M_src->vals + src_start, M_src->vals + src_end, M_dst->vals + dst_start);
    }
}



#define INSTANTIATE_T_I(T,I) \
template class submatrix_csx_csy_prune<T,I>;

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
