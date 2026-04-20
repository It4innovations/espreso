
#ifndef SRC_MATH_PRIMITIVES_NEW_MULTI_VECTOR_DENSE_VIEW_NEW_H_
#define SRC_MATH_PRIMITIVES_NEW_MULTI_VECTOR_DENSE_VIEW_NEW_H_

#include "math/primitives_new/vector_base_new.h"
#include "basis/utilities/utils.h"

#include <cstring>



namespace espreso {



template<typename T, typename I>
struct MultiVectorDenseView_new : public VectorBase_new
{
public: // the user promises not to modify these values (I don't want to implement getters everywhere)
    size_t num_vectors = 0;
    I * offsets = nullptr;
    T * vals = nullptr;
    bool was_set = false;
public:
    using VectorBase_new::size;
public:
    MultiVectorDenseView_new() = default;
    MultiVectorDenseView_new(const MultiVectorDenseView_new &) = default;
    MultiVectorDenseView_new(MultiVectorDenseView_new &&) = default;
    MultiVectorDenseView_new & operator=(const MultiVectorDenseView_new &) = default;
    MultiVectorDenseView_new & operator=(MultiVectorDenseView_new &&) = default;
    virtual ~MultiVectorDenseView_new() = default;
public:
    void set_view(size_t num_vectors_, size_t total_size_, I * offsets_, T * vals_)
    {
        if(was_set) eslog::error("can only set yet-uninitialized multivector view\n");
        num_vectors = num_vectors_;
        size = total_size_;
        offsets = offsets_;
        vals = vals_;
        was_set = true;
    }
    T & at(size_t idx_outer, size_t idx_inner)
    {
        // assume the user knows what they are doing and does not access invalid memory, e.g. in GPU
        return vals[offsets[idx_outer] + idx_inner];
    }
    // cannot have get_vector_view(i), because offsets might be in GPU memory which is inaccessible, and I need to offsets to get the size of i-th vector
    void print(const char * name = "", char method = 'A')
    {
        if constexpr(utils::is_real<T>()) {
            eslog::info("MultiVectorDense %s, size %lld, num_vectors %lld\n", name, size, num_vectors);
            if(method == 'A') {
                eslog::info("offsets: ");
                for(size_t i = 0; i <= num_vectors; i++) eslog::info("%lld ", (long long)offsets[i]);
                eslog::info("\n");
                eslog::info("vals: ");
                for(size_t i = 0; i < size; i++) {
                    if constexpr(std::is_floating_point_v<T>) {
                        double v = (double)vals[i];
                        char str[100];
                        snprintf(str, sizeof(str), "%+11.3e", v);
                        if(strstr(str, "nan") != nullptr) eslog::info("   nan      ");
                        else if(strstr(str, "inf") != nullptr) eslog::info("  %cinf      ", v > 0 ? '+' : '-');
                        else if(v == 0) eslog::info("   0        ");
                        else eslog::info(" %+11.3e", v);
                    }
                if constexpr(std::is_integral_v<T>) {
                    long long v = (long long)vals[i];
                    eslog::info(" %+11lld", v);
                }
                }
                eslog::info("\n");
            }
            if(method == 'S') {
                for(size_t i = 0; i < num_vectors; i++) {
                    I start = offsets[i];
                    I end = offsets[i+1];
                    eslog::info("subvector %3zu, %6lld -> %6lld:", i, (long long)start, (long long)end);
                    for(I j = start; j < end; j++) {
                        double v = (double)vals[j];
                        char str[100];
                        snprintf(str, sizeof(str), "%+11.3e", v);
                        if(strstr(str, "nan") != nullptr) eslog::info("   nan      ");
                        else if(strstr(str, "inf") != nullptr) eslog::info("  %cinf      ", v > 0 ? '+' : '-');
                        else if(v == 0) eslog::info("   0        ");
                        else eslog::info(" %+11.3e", v);
                    }
                    eslog::info("\n");
                }
            }
        }
        if constexpr(utils::is_complex<T>()) {
            eslog::error("print not supported for complex types\n");
        }
    }
};



}



#endif /* SRC_MATH_PRIMITIVES_NEW_MULTI_VECTOR_DENSE_VIEW_NEW_H_ */
