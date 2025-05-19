
#ifndef SRC_ANALYSIS_ASSEMBLER_STRUCTURALMECHANICS_OP_FORCE_H_
#define SRC_ANALYSIS_ASSEMBLER_STRUCTURALMECHANICS_OP_FORCE_H_

#include "analysis/assembler/general/boundarycondition.h"

namespace espreso {

struct Force: public BoundaryCondition {
    const char* name() const { return "Force"; }

    Force()
    {

    }

    void activate(ECFExpressionVector *force)
    {
        BoundaryCondition::activate(force);
    }

    void activate(double *source, serializededata<esint, esint>::const_iterator enodes, serializededata<esint, esint>::const_iterator end)
    {
        BoundaryCondition::activate(source, enodes, end);
    }

    void activate(double *source, esint begin, esint end)
    {
        BoundaryCondition::activate(source, begin, end);
    }
};

template <size_t nodes, size_t ndim> struct ForceSetter;
template <size_t nodes, size_t ndim> struct ForceKernel;

template <size_t ndim>
struct ForceSetter<1, ndim>: Force {
    ForceSetter(const Force &base): Force(base)
    {
        isactive = this->source != nullptr;
    }

    template <typename Element>
    void simd(Element &element)
    {
        for (size_t s = 0; s < SIMD::size; ++s, ++map.enodes) {
            if (map.enodes == map.end) break;
            for (size_t d = 0; d < ndim; ++d) {
                element.ecf.force[d][s] = source[ndim * map.enodes->at(0) + d];
            }
        }
    }
};



template <size_t ndim> struct ForceKernel<1, ndim>: public Force {
    ForceKernel(const Force &base): Force(base) {}

    template <typename Element>
    void simd(Element &element)
    {
        for (size_t d = 0; d < ndim; ++d) {
            element.f[d] = element.f[d] + element.ecf.force[d];
        }
    }
};

}

#endif /* SRC_ANALYSIS_ASSEMBLER_STRUCTURALMECHANICS_OP_FORCE_H_ */
