
#ifndef SRC_MATH_PRIMITIVES_NEW_MATRIX_DENSE_DATA_NEW_H_
#define SRC_MATH_PRIMITIVES_NEW_MATRIX_DENSE_DATA_NEW_H_

#include "math/primitives_new/matrix_dense_view_new.h"
#include "math/primitives_new/allocator_new_base.h"



namespace espreso {



template<typename T>
class MatrixDenseData_new : public MatrixDenseView_new<T>
{
public:
    using MatrixDenseView_new<T>::vals;
    using MatrixDenseView_new<T>::ld;
    using MatrixDenseView_new<T>::order;
    using MatrixDenseView_new<T>::was_set;
    using MatrixBase_new::nrows;
    using MatrixBase_new::ncols;
    using MatrixBase_new::prop;
    size_t align = 0;
    Allocator_new * ator = nullptr;
public:
    MatrixDenseData_new() = default;
    MatrixDenseData_new(const MatrixDenseData_new &) = delete;
    MatrixDenseData_new(MatrixDenseData_new && other)
    {
        std::swap(*static_cast<MatrixDenseView_new<T>*>(this), *static_cast<MatrixDenseView_new<T>*>(&other));
        std::swap(this->align, other.align);
        std::swap(this->ator, other.ator);
    }
    MatrixDenseData_new & operator=(const MatrixDenseData_new &) = delete;
    MatrixDenseData_new & operator=(MatrixDenseData_new && other)
    {
        if(this != &other) {
            std::swap(*static_cast<MatrixDenseView_new<T>*>(this), *static_cast<MatrixDenseView_new<T>*>(&other));
            std::swap(this->align, other.align);
            std::swap(this->ator, other.ator);
            other.free();
        }
        return *this;
    }
    virtual ~MatrixDenseData_new()
    {
        free();
    }
public:
    void set(size_t nrows_, size_t ncols_, char order_, size_t align_)
    {
        if(was_set) eslog::error("can only set yet-uninitialized matrix data\n");
        nrows = nrows_;
        ncols = ncols_;
        order = order_;
        align = align_;
        if(align % sizeof(T) != 0) eslog::error("incompatible alignment and sizeof(T)\n");
        size_t align_elem = align / sizeof(T);
        ld = ((this->get_size_secdary() - 1) / align_elem + 1) * align_elem;
        was_set = true;
    }
    void alloc(Allocator_new * ator_)
    {
        if(ator != nullptr) eslog::error("matrix is already allocated\n");
        if(ator_ == nullptr) eslog::error("allocator cannot be nullptr\n");
        if(ator_->get_align() != align) eslog::error("align mismatch\n");
        if(!was_set) eslog::error("matrix has not been set\n");
        ator = ator_;
        if(nrows > 0 && ncols > 0) {
            vals = ator->template alloc<T>(this->get_size_primary() * ld);
        }
    }
    void set_and_alloc(size_t nrows_, size_t ncols_, char order_, Allocator_new * ator_)
    {
        set(nrows_, ncols_, order_, ator_->get_align());
        alloc(ator_);
    }
    void free()
    {
        if(ator != nullptr) {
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
        if(!was_set) eslog::error("matrix was not set\n");
        size_t mem_total = this->get_size_primary() * ld * sizeof(T);
        return mem_total;
    }
};



}



#endif /* SRC_MATH_PRIMITIVES_NEW_MATRIX_DENSE_DATA_NEW_H_ */
