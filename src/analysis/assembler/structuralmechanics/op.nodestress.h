
#ifndef SRC_ANALYSIS_ASSEMBLER_STRUCTURALMECHANICS_OP_NODESTRESS_H_
#define SRC_ANALYSIS_ASSEMBLER_STRUCTURALMECHANICS_OP_NODESTRESS_H_

#include "analysis/assembler/general/boundarycondition.h"

namespace espreso {

struct NodeStress: public BoundaryCondition {
    const char* name() const { return "Force"; }

    NodeStress()
    {

    }

    void activate(double *source, serializededata<esint, esint>::const_iterator enodes, serializededata<esint, esint>::const_iterator end, StructuralMechanicsGlobalSettings::ELEMENT_BEHAVIOUR behaviour)
    {
        this->behaviour = behaviour;
        BoundaryCondition::activate(source, enodes, end);
    }

    StructuralMechanicsGlobalSettings::ELEMENT_BEHAVIOUR behaviour;
};

template <size_t nodes, size_t ndim> struct NodeStressSetter;
template <size_t nodes, size_t ndim> struct NodeStressKernel;

template <size_t nodes, size_t ndim>
struct NodeStressSetter: NodeStress {
    NodeStressSetter(const NodeStress &base): NodeStress(base)
    {
        isactive = this->source != nullptr;
    }

    template <typename Element>
    void simd(Element &element)
    {
        for (size_t s = 0; s < SIMD::size; ++s, ++map.enodes) {
            if (map.enodes == map.end) break;
            for (size_t n = 0; n < nodes; ++n) {
                for (size_t d = 0; d < ndim; ++d) {
                    element.ecf.nodeStress[n][d][s] = source[ndim * map.enodes->at(n) + d];
                }
            }
        }
    }
};

template <size_t nodes, size_t ndim> struct NodeStressKernel;

template <size_t nodes>
struct NodeStressKernel<nodes, 2>: NodeStress {
    NodeStressKernel(const NodeStress &base): NodeStress(base) {}

    template <typename Element>
    void simd(Element &element, size_t gp)
    {
        SIMD stress[2];
        for (size_t n = 0; n < nodes; ++n) {
            stress[0] = stress[0] + load1(element.N[gp][n]) * element.ecf.nodeStress[n][0];
            stress[1] = stress[1] + load1(element.N[gp][n]) * element.ecf.nodeStress[n][1];
        }
        switch (behaviour) {
        case StructuralMechanicsConfiguration::ELEMENT_BEHAVIOUR::PLANE_STRAIN:
        case StructuralMechanicsConfiguration::ELEMENT_BEHAVIOUR::PLANE_STRESS:
        case StructuralMechanicsConfiguration::ELEMENT_BEHAVIOUR::PLANE_STRESS_WITH_THICKNESS:
            for (size_t n = 0; n < nodes; ++n) {
                SIMD scale = element.det * load1(element.w[gp]) * load1(element.N[gp][n]);
                element.f[0 * nodes + n] = element.f[0 * nodes + n] + scale * stress[0];
                element.f[1 * nodes + n] = element.f[1 * nodes + n] + scale * stress[1];
            }
            break;
        case StructuralMechanicsConfiguration::ELEMENT_BEHAVIOUR::AXISYMMETRIC:
            for (size_t n = 0; n < nodes; ++n) {
                SIMD scale = element.det * load1(element.w[gp]) * load1(2 * M_PI) * element.coords.gp[0] * load1(element.N[gp][n]);
                element.f[0 * nodes + n] = element.f[0 * nodes + n] + scale * stress[0];
                element.f[1 * nodes + n] = element.f[1 * nodes + n] + scale * stress[1];
            }
            break;
        }
    }
};

template <size_t nodes>
struct NodeStressKernel<nodes, 3>: NodeStress {
    NodeStressKernel(const NodeStress &base): NodeStress(base) {}

    template <typename Element>
    void simd(Element &element, size_t gp)
    {
        SIMD stress[3];
        for (size_t n = 0; n < nodes; ++n) {
            stress[0] = stress[0] + load1(element.N[gp][n]) * element.ecf.nodeStress[n][0];
            stress[1] = stress[1] + load1(element.N[gp][n]) * element.ecf.nodeStress[n][1];
            stress[2] = stress[2] + load1(element.N[gp][n]) * element.ecf.nodeStress[n][2];
        }
        for (size_t n = 0; n < nodes; ++n) {
            SIMD scale = element.det * load1(element.w[gp]) * load1(element.N[gp][n]);
            element.f[0 * nodes + n] = element.f[0 * nodes + n] + scale * stress[0];
            element.f[1 * nodes + n] = element.f[1 * nodes + n] + scale * stress[1];
            element.f[2 * nodes + n] = element.f[2 * nodes + n] + scale * stress[2];
        }
    }
};

}

#endif /* SRC_ANALYSIS_ASSEMBLER_STRUCTURALMECHANICS_OP_NODESTRESS_H_ */
