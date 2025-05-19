
#include "algorithms.h"
#include "basis/structures/intervaltree.h"
#include "esinfo/eslog.h"
#include "esinfo/ecfinfo.h"
#include "output/visualization/debug.h"

#include <cstdio>

using namespace espreso;

bool mesh::getSimpleInterfaceLine(const LineP2 &from, const LinePVN &to, double maxGap, double maxAngle, SimpleInterfaceLine &interface)
{
    Point w1 = from.p0 - to.p, w2 = from.p1 - to.p;
    if (std::fabs(to.n * w1) > maxGap && std::fabs(to.n * w2) > maxGap) {
        return false; // too far
    }
    if (std::fabs(LinePVN(from).n * to.n) < maxAngle) {
        return false; // big angle
    }

    double c1 = w1 * to.v, c2 = w2 * to.v;
    if (c1 <= 0 && c2 <= 0) {
        return false; // both on the left side
    }
    double cv = to.v * to.v;
    if (cv <= c1 && cv <= c2) {
        return false; // both on the right side
    }

    double b1 = c1 / cv, b2 = c2 / cv;
    if (b2 < b1) {
        interface.from.begin = 1 < b1 ? (b1 - 1) / (b1 - b2) : 0;
        interface.from.end   = b2 < 0 ? (b1 - 0) / (b1 - b2) : 1;
        interface.to.begin = b2 < 0 ? 0 : b2;
        interface.to.end   = 1 < b1 ? 1 : b1;
    } else {
        interface.from.begin = b1 < 0 ? (0 - b1) / (b2 - b1) : 0;
        interface.from.end   = 1 < b2 ? (1 - b1) / (b2 - b1) : 1;
        interface.to.begin = b1 < 0 ? 0 : b1;
        interface.to.end   = 1 < b2 ? 1 : b2;
    }
    return true;
}

void mesh::getCommonInterface(const SimpleMesh2D &from, const SimpleMesh2D &to, double maxGap, double maxAngle, std::vector<SimpleInterfaceLine> &interface)
{
    auto minmax = [] (const SimpleMesh2D &mesh, esint e) {
        Point min = mesh.coordinates[mesh.nodes[mesh.offset[e]]], max = min;
        for (esint n = mesh.offset[e] + 1; n < mesh.offset[e + 1]; ++n) {
            mesh.coordinates[mesh.nodes[n]].minmax(min, max);
        }
        return std::make_pair(min, max);
    };

    std::vector<Point> emin, emax;
    for (esint e = 0; e < from.size; ++e) {
        auto [min, max] = minmax(from, e);
        emin.push_back(min);
        emax.push_back(max);
    }

    IntervalTree tree(emin, emax);
    SimpleInterfaceLine interfaceLine;

    std::vector<esint> intervals;
    for (esint e = 0; e < to.size; ++e) {
        auto [min, max] = minmax(to, e);
        interfaceLine.to.element = e;
        switch (to.epointer[e]->code) {
        case Element::CODE::LINE2: {
            const LinePVN toLine(to.coordinates[to.nodes[to.offset[e]]], to.coordinates[to.nodes[to.offset[e] + 1]]);
            Point bound = toLine.n.abs() * maxGap;
            intervals.clear();
            tree.traverse(1, min - bound, max + bound, intervals);
            for (size_t i = 0; i < intervals.size(); ++i) {
                for (auto p = tree.permutation.cbegin() + tree.begin(intervals[i]); p != tree.permutation.cbegin() + tree.end(intervals[i]); ++p) {
                    interfaceLine.from.element = *p;
                    switch (from.epointer[*p]->code) {
                    case Element::CODE::LINE2: {
                        LineP2 fromLine(from.coordinates[from.nodes[from.offset[*p]]], from.coordinates[from.nodes[from.offset[*p] + 1]]);
                        if (getSimpleInterfaceLine(fromLine, toLine, maxGap, maxAngle, interfaceLine)) {
                            interface.push_back(interfaceLine);
                        }
                    } break;
                    default:
                        eslog::error("unsupported element in getCommonInterface2D\n");
                    }
                }
            }
        } break;
        default:
            eslog::error("unsupported element in getCommonInterface2D\n");
        }
    }

    if (info::ecf->output.debug) {
        std::vector<Point> toPoints, fromPoints;
        std::vector<esint> toElements, fromElements;
        std::vector<esint> toOffsets = { 0 }, fromOffsets = { 0};
        for (size_t i = 0; i < interface.size(); ++i) {
            auto add = [] (const SimpleMesh2D &mesh, esint e, double t1, double t2, std::vector<Point> &points, std::vector<esint> &elements, std::vector<esint> &offsets) {
                LinePV line(mesh.coordinates[mesh.nodes[mesh.offset[e]]], mesh.coordinates[mesh.nodes[mesh.offset[e] + 1]]);
                elements.push_back(points.size());
                points.push_back(line.p + line.v * t1);
                elements.push_back(points.size());
                points.push_back(line.p + line.v * t2);
                offsets.push_back(elements.size());
            };

            add(to, interface[i].to.element, interface[i].to.begin, interface[i].to.end, toPoints, toElements, toOffsets);
            add(from, interface[i].from.element, interface[i].from.begin, interface[i].from.end, fromPoints, fromElements, toOffsets);
        }

        DebugOutput::linearFaces("common_interface_from", fromPoints, fromElements, fromOffsets);
        DebugOutput::linearFaces("common_interface_to", toPoints, toElements, toOffsets);
    }
}

void mesh::fromFacesToNodes(std::vector<SimpleInterfaceLine> &interface, const SimpleMesh2D &from, const std::vector<double> &dataFrom, const SimpleMesh2D &to, std::vector<double> &dataTo)
{
//    printf("FROM:\n");
//    for (esint i = 0; i < from.size; ++i) {
//        printf("%d: %.4f\n", i, dataFrom[i]);
//    }
    for (size_t i = 0; i < interface.size(); ++i) {
//        printf("INTERFACE %3d %.3f %.3f TO %3d %.3f %.3f\n", interface[i].from.element, interface[i].from.begin, interface[i].from.end, interface[i].to.element, interface[i].to.begin, interface[i].to.end);
        dataTo[interface[i].to.element] += (interface[i].to.end - interface[i].to.begin) * dataFrom[interface[i].from.element];
    }
//
//    printf("TO:\n");
//    for (esint i = 0; i < to.size; ++i) {
//        printf("%d: %.4f\n", i, dataTo[i]);
//    }
}

void mesh::getCommonInterface(const SimpleMesh3D &from, const SimpleMesh3D &to, double maxGap, double maxAngle, std::vector<SimpleInterfaceTriangle> &interface)
{

}

void mesh::fromFacesToNodes(std::vector<SimpleInterfaceTriangle> &interface, const SimpleMesh3D &from, const std::vector<double> &dataFrom, const SimpleMesh3D &to, std::vector<double> &dataTo)
{
    for (size_t i = 0; i < interface.size(); ++i) {
        printf("FROM %3d %.3f %.3f TO %3d %.3f %.3f\n", interface[i].from.element, interface[i].from.begin, interface[i].from.end, interface[i].to.element, interface[i].to.begin, interface[i].to.end);
    }
}

