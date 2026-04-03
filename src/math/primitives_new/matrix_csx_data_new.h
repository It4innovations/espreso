
#ifndef SRC_MATH_PRIMITIVES_NEW_MATRIX_CSX_DATA_NEW_H_
#define SRC_MATH_PRIMITIVES_NEW_MATRIX_CSX_DATA_NEW_H_

#include "math/primitives_new/matrix_csx_view_new.h"



namespace espreso {



template<typename T, typename I>
struct MatrixCsxData_new : public MatrixCsxView_new<T,I>
{
public:
    using MatrixCsxView_new<T,I>::ator;
    using MatrixCsxView_new<T,I>::ptrs;
    using MatrixCsxView_new<T,I>::idxs;
    using MatrixCsxView_new<T,I>::vals;
    using MatrixCsxView_new<T,I>::nnz;
    using MatrixCsxView_new<T,I>::order;
    using MatrixCsxView_new<T,I>::was_set;
    using MatrixBase_new::nrows;
    using MatrixBase_new::ncols;
    using MatrixBase_new::prop;
    bool allocated = false;
public:
    MatrixCsxData_new() = default;
    MatrixCsxData_new(const MatrixCsxData_new &) = delete;
    MatrixCsxData_new(MatrixCsxData_new && other)
    {
        std::swap(*static_cast<MatrixCsxView_new<T,I>*>(this), *static_cast<MatrixCsxView_new<T,I>*>(&other));
        std::swap(this->allocated, other.allocated);
    }
    MatrixCsxData_new & operator=(const MatrixCsxData_new &) = delete;
    MatrixCsxData_new & operator=(MatrixCsxData_new && other)
    {
        if(this != &other) {
            std::swap(*static_cast<MatrixCsxView_new<T,I>*>(this), *static_cast<MatrixCsxView_new<T,I>*>(&other));
            std::swap(this->allocated, other.allocated);
            other.free();
        }
        return *this;
    }
    virtual ~MatrixCsxData_new()
    {
        free();
    }
public:
    void set(size_t nrows_, size_t ncols_, size_t nnz_, char order_, Allocator_new * ator_)
    {
        if(was_set) eslog::error("can only set yet-uninitialized matrix view\n");
        nrows = nrows_;
        ncols = ncols_;
        nnz = nnz_;
        order = order_;
        ator = ator_;
        was_set = true;
    }
    void alloc()
    {
        if(!was_set) eslog::error("matrix has not been set\n");
        if(ator == nullptr) eslog::error("matrix data has not been set\n");
        if(allocated) eslog::error("matrix is already allocated\n");
        ptrs = ator->template alloc<I>(this->get_size_primary() + 1);
        if(nnz > 0) {
            idxs = ator->template alloc<I>(nnz);
            vals = ator->template alloc<T>(nnz);
        }
        allocated = true;
    }
    void free()
    {
        if(allocated) {
            ator->free(ptrs);
            ator->free(idxs);
            ator->free(vals);
            allocated = false;
        }
    }
    void clear()
    {
        free();
        nrows = 0;
        ncols = 0;
        ator = nullptr;
        was_set = false;
    }
public:
    size_t get_memory_impact() const
    {
        size_t mem_ptrs = (this->get_size_primary() + 1) * sizeof(I);
        size_t mem_idxs = nnz * sizeof(I);
        size_t mem_vals = nnz * sizeof(T);
        mem_ptrs = utils::round_up(mem_ptrs, ator->get_align());
        mem_idxs = utils::round_up(mem_idxs, ator->get_align());
        mem_vals = utils::round_up(mem_vals, ator->get_align());
        size_t mem_total = mem_ptrs + mem_idxs + mem_vals;
        return mem_total;
    }
};



}



#endif /* SRC_MATH_PRIMITIVES_NEW_MATRIX_CSX_DATA_NEW_H_ */
