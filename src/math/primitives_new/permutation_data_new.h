
#ifndef SRC_MATH_PRIMITIVES_NEW_PERMUTATION_DATA_NEW_H_
#define SRC_MATH_PRIMITIVES_NEW_PERMUTATION_DATA_NEW_H_

#include "math/primitives_new/permutation_view_new.h"
#include "math/primitives_new/allocator_new_base.h"



namespace espreso {



template<typename T>
struct PermutationData_new : public PermutationView_new<T>
{
public:
    using PermutationView_new<T>::dst_to_src;
    using PermutationView_new<T>::src_to_dst;
    using PermutationView_new<T>::was_set;
    using VectorBase_new::size;
    Allocator_new * ator = nullptr;
    size_t align = 0;
public:
    PermutationData_new() = default;
    PermutationData_new(const PermutationData_new &) = delete;
    PermutationData_new(PermutationData_new && other)
    {
        std::swap(*static_cast<PermutationView_new<T>*>(this), *static_cast<PermutationView_new<T>*>(&other));
        std::swap(this->align, other.align);
        std::swap(this->ator, other.ator);
    }
    PermutationData_new & operator=(const PermutationData_new &) = delete;
    PermutationData_new & operator=(PermutationData_new && other)
    {
        if(this != &other) {
            std::swap(*static_cast<PermutationView_new<T>*>(this), *static_cast<PermutationView_new<T>*>(&other));
            std::swap(this->align, other.align);
            std::swap(this->ator, other.ator);
            other.free();
        }
        return *this;
    }
    virtual ~PermutationData_new()
    {
        free();
    }
public:
    void set(size_t size_, size_t align_)
    {
        if(was_set) eslog::error("can only set yet-uninitialized permutation data\n");
        size = size_;
        align = align_;
        was_set = true;
    }
    void alloc(Allocator_new * ator_)
    {
        if(ator != nullptr) eslog::error("permutation is already allocated\n");
        if(ator_ == nullptr) eslog::error("allocator cannot be nullptr\n");
        if(ator_->get_align() != align) eslog::error("align mismatch\n");
        if(!was_set) eslog::error("permutation has not been set\n");
        ator = ator_;
        if(size > 0) {
            dst_to_src = ator->template alloc<T>(size);
            src_to_dst = ator->template alloc<T>(size);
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
            ator->free(dst_to_src);
            ator->free(src_to_dst);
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
        size_t total_mem = 2 * mem;
        return total_mem;
    }
};



}



#endif /* SRC_MATH_PRIMITIVES_NEW_PERMUTATION_DATA_NEW_H_ */
