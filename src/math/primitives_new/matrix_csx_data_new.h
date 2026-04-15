
#ifndef SRC_MATH_PRIMITIVES_NEW_MATRIX_CSX_DATA_NEW_H_
#define SRC_MATH_PRIMITIVES_NEW_MATRIX_CSX_DATA_NEW_H_

#include "math/primitives_new/matrix_csx_view_new.h"
#include "math/primitives_new/allocator_new_base.h"



namespace espreso {



template<typename T, typename I>
struct MatrixCsxData_new : public MatrixCsxView_new<T,I>
{
public:
    using MatrixCsxView_new<T,I>::ptrs;
    using MatrixCsxView_new<T,I>::idxs;
    using MatrixCsxView_new<T,I>::vals;
    using MatrixCsxView_new<T,I>::nnz;
    using MatrixCsxView_new<T,I>::order;
    using MatrixCsxView_new<T,I>::was_set;
    using MatrixBase_new::nrows;
    using MatrixBase_new::ncols;
    using MatrixBase_new::prop;
    size_t align = 0;
    Allocator_new * ator = nullptr;
public:
    MatrixCsxData_new() = default;
    MatrixCsxData_new(const MatrixCsxData_new &) = delete;
    MatrixCsxData_new(MatrixCsxData_new && other)
    {
        std::swap(*static_cast<MatrixCsxView_new<T,I>*>(this), *static_cast<MatrixCsxView_new<T,I>*>(&other));
        std::swap(this->align, other.align);
        std::swap(this->ator, other.ator);
    }
    MatrixCsxData_new & operator=(const MatrixCsxData_new &) = delete;
    MatrixCsxData_new & operator=(MatrixCsxData_new && other)
    {
        if(this != &other) {
            std::swap(*static_cast<MatrixCsxView_new<T,I>*>(this), *static_cast<MatrixCsxView_new<T,I>*>(&other));
            std::swap(this->align, other.align);
            std::swap(this->ator, other.ator);
            other.free();
        }
        return *this;
    }
    virtual ~MatrixCsxData_new()
    {
        free();
    }
public:
    void set(size_t nrows_, size_t ncols_, size_t nnz_, char order_, size_t align_)
    {
        if(was_set) eslog::error("can only set yet-uninitialized matrix view\n");
        nrows = nrows_;
        ncols = ncols_;
        nnz = nnz_;
        order = order_;
        align = align_;
        was_set = true;
    }
    void alloc(Allocator_new * ator_)
    {
        if(ator != nullptr) eslog::error("matrix is already allocated\n");
        if(ator_ == nullptr) eslog::error("allocator cannot be nullptr\n");
        if(ator_->get_align() != align) eslog::error("align mismatch\n");
        if(!was_set) eslog::error("matrix has not been set\n");
        ator = ator_;
        ptrs = ator->template alloc<I>(this->get_size_primary() + 1);
        if(nnz > 0) {
            idxs = ator->template alloc<I>(nnz);
            vals = ator->template alloc<T>(nnz);
        }
    }
    void set_and_alloc(size_t nrows_, size_t ncols_, size_t nnz_, char order_, Allocator_new * ator_)
    {
        set(nrows_, ncols_, nnz_, order_, ator_->get_align());
        alloc(ator_);
    }
    void free()
    {
        if(ator != nullptr) {
            ator->free(ptrs);
            ator->free(idxs);
            ator->free(vals);
            ator = nullptr;
        }
    }
    void clear()
    {
        free();
        nrows = 0;
        ncols = 0;
        was_set = false;
    }
public:
    size_t get_memory_impact() const
    {
        size_t mem_ptrs = (this->get_size_primary() + 1) * sizeof(I);
        size_t mem_idxs = nnz * sizeof(I);
        size_t mem_vals = nnz * sizeof(T);
        mem_ptrs = utils::round_up(mem_ptrs, align);
        mem_idxs = utils::round_up(mem_idxs, align);
        mem_vals = utils::round_up(mem_vals, align);
        size_t mem_total = mem_ptrs + mem_idxs + mem_vals;
        return mem_total;
    }
};



}



#endif /* SRC_MATH_PRIMITIVES_NEW_MATRIX_CSX_DATA_NEW_H_ */
