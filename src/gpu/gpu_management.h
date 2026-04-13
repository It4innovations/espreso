
#ifndef SRC_GPU_MANAGEMENT_H_
#define SRC_GPU_MANAGEMENT_H_

#include <vector>
#include <functional>

#include "math/primitives/print.h"
#include "math/primitives/vector_dense.h"
#include "math/primitives/matrix_dense.h"
#include "math/primitives/matrix_csr.h"
#include "math/primitives_new/matrix_csx_view_new.h"
#include "math/primitives_new/matrix_dense_view_new.h"
#include "math/primitives_new/multi_vector_dense_view_new.h"
#include "math/primitives_new/vector_dense_view_new.h"
#include "math/primitives_new/permutation_view_new.h"

namespace espreso {
namespace gpu {
namespace mgm {

    enum struct gpu_wrapper_impl {
        NONE,
        CUDA,
        ROCM,
        ONEAPI
    };

    gpu_wrapper_impl get_implementation();

    inline bool is_linked()
    {
        return (get_implementation() != gpu_wrapper_impl::NONE);
    }

    bool is_available();

    struct _device;
    using device = std::shared_ptr<_device>;

    struct _queue;
    using queue = std::shared_ptr<_queue>;

    struct _mempool;
    using mempool = std::shared_ptr<_mempool>;

    struct _graph;
    using graph = std::shared_ptr<_graph>;

    device get_device_by_mpi(int mpi_rank, int mpi_size);

    int _internal_get_local_gpu_idx(int device_count);

    void init_gpu(device & d);

    void set_device(device & d); // global variable representing the device thas is being used

    void queue_create(queue & q);

    void queue_destroy(queue & q);

    void queue_async_barrier(const std::vector<queue> & waitfor, const std::vector<queue> & waitin);

    void queue_wait(queue & q);

    void device_wait();

    size_t get_device_memory_capacity();

    size_t get_device_memory_free();

    size_t get_natural_pitch_align();

    void * memalloc_device(size_t num_bytes);

    void * memalloc_device_2d(size_t num_chunks, size_t bytes_per_chunk, size_t & pitch);

    void memfree_device(void * ptr);
    
    void memalloc_device_max(void * & memory, size_t & memory_size_B, size_t max_needed);

    void * memalloc_hostpinned(size_t num_bytes);

    void memfree_hostpinned(void * ptr);

    void * memalloc_device_async(queue & q, size_t num_bytes, mempool * mp = nullptr);

    void memfree_device_async(queue & q, void * ptr);

    void memalloc_device_async_mempool_grow(mempool * mp);

    void memalloc_device_async_mempool_shrink(mempool * mp);

    void mempool_create(mempool & mp);

    void mempool_destroy(mempool & mp);

    void submit_host_function(queue & q, const std::function<void(void)> & f);

    graph graph_create_capture(queue & q, const std::function<void(void)> & f);

    void graph_update_recapture(queue & q, graph & g, const std::function<void(void)> & f);

    void graph_destroy(graph & gi);

    void graph_submit(queue & q, graph & g);

    bool queue_is_graph_capturing(queue & q);

    template<typename T>
    void copy_submit(queue & q, T * dst, T const * src, size_t num_elements);

    template<typename T, typename I, typename Ao, typename Ai>
    void copy_submit(queue & q, Vector_Dense<T,I,Ao> & output, const Vector_Dense<T,I,Ai> & input);

    template<typename T, typename I, typename Ao, typename Ai>
    void copy_submit(queue & q, Matrix_Dense<T,I,Ao> & output, const Matrix_Dense<T,I,Ai> & input);

    template<typename T, typename I, typename Ao, typename Ai>
    void copy_submit(queue & q, Matrix_CSR<T,I,Ao> & output, const Matrix_CSR<T,I,Ai> & input, bool copy_pattern = true, bool copy_vals = true);

    template<typename T>
    void copy_submit(queue & q, PermutationView_new<T> & src, PermutationView_new<T> & dst);

    template<typename T>
    void copy_submit(queue & q, VectorDenseView_new<T> & src, VectorDenseView_new<T> & dst);

    template<typename T, typename I>
    void copy_submit(queue & q, MultiVectorDenseView_new<T,I> & src, MultiVectorDenseView_new<T,I> & dst, bool copy_pattern = true, bool copy_values = true);

    template<typename T>
    void copy_submit(queue & q, MatrixDenseView_new<T> & src, MatrixDenseView_new<T> & dst);

    template<typename T, typename I>
    void copy_submit(queue & q, MatrixCsxView_new<T,I> & src, MatrixCsxView_new<T,I> & dst, bool copy_pattern = true, bool copy_vals = true);

    void memset_submit(queue & q, void * ptr, size_t num_bytes, char val);

    inline char operation_combine(char op1, char op2)
    {
        bool trans1 = (op1 == 'T' || op1 == 'H');
        bool trans2 = (op2 == 'T' || op2 == 'H');
        bool conj1 = (op1 == 'C' || op1 == 'H');
        bool conj2 = (op2 == 'C' || op2 == 'H');
        bool trans = (trans1 != trans2);
        bool conj = (conj1 != conj2);
        if(!trans && !conj) return 'N';
        if(!trans &&  conj) return 'C';
        if( trans && !conj) return 'T';
        if( trans &&  conj) return 'H';
        return '_';
    }

    inline char operation_remove_conj(char op)
    {
        switch(op) {
            case 'N':
            case 'C':
                return 'N';
            case 'T':
            case 'H':
                return 'T';
            default:
                return '_';
        }
    }

    inline char order_change(char order)
    {
        if(order == 'R') return 'C';
        if(order == 'C') return 'R';
        return '_';
    }

    inline char side_change(char side)
    {
        if(side == 'L') return 'R';
        if(side == 'R') return 'L';
        return '_';
    }

    inline char fill_change(char fill)
    {
        if(fill == 'U') return 'L';
        if(fill == 'L') return 'U';
        return '_';
    }

    class Ad // Allocator device
    {
    public:
        static constexpr bool is_data_host_accessible = false;
        static constexpr bool is_data_device_accessible = true;
        static constexpr bool always_equal = true; // data are allocated from the same globally-set device
    public:
        void * allocate(size_t num_bytes)
        {
            return memalloc_device(num_bytes);
        }
        void deallocate(void * ptr)
        {
            memfree_device(ptr);
        }
        template<typename T>
        T * allocate(size_t count)
        {
            return reinterpret_cast<T*>(allocate(count * sizeof(T)));
        }
    };

    class Ah // Allocator host
    {
    public:
        static constexpr bool is_data_host_accessible = true;
        static constexpr bool is_data_device_accessible = false;
        static constexpr bool always_equal = true;
    public:
        void * allocate(size_t num_bytes)
        {
            return memalloc_hostpinned(num_bytes);
        }
        void deallocate(void * ptr)
        {
            memfree_hostpinned(ptr);
        }
        template<typename T>
        T * allocate(size_t count)
        {
            return reinterpret_cast<T*>(allocate(count * sizeof(T)));
        }
    };

    template<typename T, typename I, typename A>
    void print_vector(queue & q, const Vector_Dense<T,I,A> & vec, const char * name = "")
    {
        if constexpr(A::is_data_host_accessible) {
            math::print_vector(vec, name);
        }
        else if constexpr(A::is_data_device_accessible) {
            Vector_Dense<T,I,Ah> vec_host;
            vec_host.resize(vec);
            copy_submit(q, vec_host, vec);
            queue_wait(q);
            print_vector(q, vec_host, name);
        }
        else {
            static_assert(true, "weird vector with inaccessible data");
        }
    }

    template<typename T, typename I, typename A>
    void print_matrix_dense(queue & q, const Matrix_Dense<T,I,A> & matrix, const char * name = "")
    {
        if constexpr(A::is_data_host_accessible) {
            math::print_matrix_dense(matrix, name);
        }
        else if constexpr(A::is_data_device_accessible) {
            Matrix_Dense<T,I,Ah> matrix_host;
            matrix_host.resize(matrix);
            copy_submit(q, matrix_host, matrix);
            queue_wait(q);
            print_matrix_dense(q, matrix_host, name);
        }
        else {
            static_assert(true, "weird matrix with inaccessible data");
        }
    }

    template<typename T, typename I, typename A>
    void print_matrix_csr_as_dense(queue & q, const Matrix_CSR<T,I,A> & matrix, const char * name = "")
    {
        if constexpr(A::is_data_host_accessible) {
            math::print_matrix_csr_as_dense(matrix, name);
        }
        else if constexpr(A::is_data_device_accessible) {
            Matrix_CSR<T,I,Ah> matrix_host;
            matrix_host.resize(matrix);
            copy_submit(q, matrix_host, matrix);
            queue_wait(q);
            print_matrix_csr_as_dense(q, matrix_host, name);
        }
        else {
            static_assert(true, "weird matrix with inaccessible data");
        }
    }

    template<typename T, typename I, typename A>
    void print_matrix_csr_arrays(queue & q, const Matrix_CSR<T,I,A> & matrix, const char * name = "")
    {
        if constexpr(A::is_data_host_accessible) {
            math::print_matrix_csr_arrays(matrix, name);
        }
        else if constexpr(A::is_data_device_accessible) {
            Matrix_CSR<T,I,Ah> matrix_host;
            matrix_host.resize(matrix);
            copy_submit(q, matrix_host, matrix);
            queue_wait(q);
            print_matrix_csr_arrays(q, matrix_host, name);
        }
        else {
            static_assert(true, "weird matrix with inaccessible data");
        }
    }

    template<typename T, typename I, typename A>
    void print_matrix_csr_by_rows(queue & q, const Matrix_CSR<T,I,A> & matrix, const char * name = "")
    {
        if constexpr(A::is_data_host_accessible) {
            math::print_matrix_csr_by_rows(matrix, name);
        }
        else if constexpr(A::is_data_device_accessible) {
            Matrix_CSR<T,I,Ah> matrix_host;
            matrix_host.resize(matrix);
            copy_submit(q, matrix_host, matrix);
            queue_wait(q);
            print_matrix_csr_by_rows(q, matrix_host, name);
        }
        else {
            static_assert(true, "weird matrix with inaccessible data");
        }
    }

}
}
}

#endif /* SRC_GPU_MANAGEMENT_H_ */
