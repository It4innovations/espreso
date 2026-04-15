
#ifndef SRC_MATH_PRIMITIVES_NEW_VECTOR_DENSE_DATA_NEW_H_
#define SRC_MATH_PRIMITIVES_NEW_VECTOR_DENSE_DATA_NEW_H_

#include "math/primitives_new/vector_dense_view_new.h"
#include "math/primitives_new/allocator_new_base.h"



namespace espreso {



template<typename T>
struct VectorDenseData_new : public VectorDenseView_new<T>
{
public:
    using VectorDenseView_new<T>::vals;
    using VectorDenseView_new<T>::was_set;
    using VectorBase_new::size;
    size_t align = 0;
    Allocator_new * ator = nullptr;
public:
    VectorDenseData_new() = default;
    VectorDenseData_new(const VectorDenseData_new &) = delete;
    VectorDenseData_new(VectorDenseData_new && other)
    {
        std::swap(*static_cast<VectorDenseView_new<T>*>(this), *static_cast<VectorDenseView_new<T>*>(&other));
        std::swap(this->align, other.align);
        std::swap(this->ator, other.ator);
    }
    VectorDenseData_new & operator=(const VectorDenseData_new &) = delete;
    VectorDenseData_new & operator=(VectorDenseData_new && other)
    {
        if(this != &other) {
            std::swap(*static_cast<VectorDenseView_new<T>*>(this), *static_cast<VectorDenseView_new<T>*>(&other));
            std::swap(this->align, other.align);
            std::swap(this->ator, other.ator);
            other.free();
        }
        return *this;
    }
    virtual ~VectorDenseData_new()
    {
        free();
    }
public:
    void set(size_t size_, size_t align_)
    {
        if(was_set) eslog::error("can only set yet-uninitialized vector data\n");
        size = size_;
        align = align_;
        was_set = true;
    }
    void alloc(Allocator_new * ator_)
    {
        if(ator != nullptr) eslog::error("vector is already allocated\n");
        if(ator_ == nullptr) eslog::error("allocator cannot be nullptr\n");
        if(ator_->get_align() != align) eslog::error("align mismatch\n");
        if(!was_set) eslog::error("vector has not been set\n");
        ator = ator_;
        if(size > 0) {
            vals = ator->template alloc<T>(size);
        }
    }
    void set_and_alloc(size_t size_, Allocator_new * ator_)
    {
        set(size_, ator_->get_align());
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
        size = 0;
        was_set = false;
    }
public:
    size_t get_memory_impact()
    {
        size_t mem = size * sizeof(T);
        mem = utils::round_up(mem, align);
        return mem;
    }
};



}



#endif /* SRC_MATH_PRIMITIVES_NEW_VECTOR_DENSE_DATA_NEW_H_ */
