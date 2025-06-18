
#include "algorithms.h"
#include "analysis/assembler/general/basefunctions.h"
#include "analysis/assembler/general/op.integration.h"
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
        interface.to.end   = b2 < 0 ? 0 : b2;
        interface.to.begin = 1 < b1 ? 1 : b1;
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
    for (esint e = 0; e < from.esize; ++e) {
        auto [min, max] = minmax(from, e);
        emin.push_back(min);
        emax.push_back(max);
    }

    IntervalTree tree(emin, emax);
    SimpleInterfaceLine interfaceLine;

    std::vector<esint> intervals;
    for (esint e = 0; e < to.esize; ++e) {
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
            add(from, interface[i].from.element, interface[i].from.begin, interface[i].from.end, fromPoints, fromElements, fromOffsets);
        }

        DebugOutput::linearFaces("common_interface_from", fromPoints, fromElements, fromOffsets);
        DebugOutput::linearFaces("common_interface_to", toPoints, toElements, toOffsets);
    }
}

template <Element::CODE> static void PHI(double N[], double dN[][1], double r);
template <Element::CODE> static void PSI(double N[], double dN[][1], double r);

template<>
void PHI<Element::CODE::LINE2>(double N[], double dN[][1], double r)
{
    N[0]     = 0.5 * (1 - r);
    N[1]     = 0.5 * (1 + r);
    dN[0][0] = 0.5 * (  - 1);
    dN[1][0] = 0.5 * (  + 1);
}

void mesh::nonUniformMappingFacesToNodes(std::vector<SimpleInterfaceLine> &interface, const SimpleMesh2D &from, const std::vector<double> &dataFrom, const SimpleMesh2D &to, std::vector<double> &dataTo)
{
    int dim = dataFrom.size() / from.esize;
    constexpr Element::CODE code = Element::CODE::LINE2;
    constexpr size_t nodes = 2;
    constexpr size_t gps = 2;
    constexpr size_t ndim = 2;
    constexpr size_t edim = 1;
    GeneralBoundary<nodes, gps, ndim, edim> phi, phiTo;
    IntegrationKernel<nodes, ndim, edim> integration;

    for (size_t gp = 0; gp < gps; ++gp) {
        phi.w[gp] = GaussePoints<gps>::w[gp];
        PHI<code>(phi.N[gp], phi.dN[gp], GaussePoints<gps>::gps[gp]);
    }

    constexpr bool print = false;
    if constexpr (print) {
        printf("FROM:\n");
        for (esint i = 0; i < from.esize; ++i) {
            for (int d = 0; d < dim; ++d) {
                printf(" %+8.4e", dataFrom[dim * i + d]);
            }
            printf("\n");
        }
    }

    std::fill(dataTo.begin(), dataTo.end(), 0);
    for (size_t i = 0; i < interface.size(); ++i) {
        esint s = interface[i].to.element;
        esint f = interface[i].from.element;

        // generalize to other elements
        LinePV pv(to.coordinates[to.nodes[to.offset[s]]], to.coordinates[to.nodes[to.offset[s] + 1]]);
        Point p0 = pv.p + pv.v * interface[i].to.begin, p1 = pv.p + pv.v * interface[i].to.end;

        phi.coords.node[0][0][0] = p0.x; phi.coords.node[1][0][0] = p1.x;
        phi.coords.node[0][1][0] = p0.y; phi.coords.node[1][1][0] = p1.y;

        for (size_t gp = 0; gp < gps; ++gp) {
            PHI<code>(phiTo.N[gp], phiTo.dN[gp], 2 * interface[i].to.begin + (GaussePoints<gps>::gps[gp] + 1) * (interface[i].to.end - interface[i].to.begin) - 1);
            integration.coords(phi, gp);
            for (int n = 0; n < to.epointer[s]->nodes; ++n) {
                esint I = to.nodes[to.offset[s] + n];
                for (int d = 0; d < dim; ++d) {
                    dataTo[I * dim + d] += phi.det[0] * phi.w[gp] * phiTo.N[gp][n] * dataFrom[f * dim + d];
                }
            }
        }
    }

    if constexpr (print) {
        printf("TO:\n");
        for (esint i = 0; i < to.nsize; ++i) {
            for (int d = 0; d < dim; ++d) {
                printf(" %+8.4e", dataTo[dim * i + d]);
            }
            printf("\n");
        }
    }
}

RotationTo2D::RotationTo2D(const Segment3D &segment)
{
    planeNormal = Point::cross(segment.p[2] - segment.p[0], segment.p[3] - segment.p[1]).normalize();

    if (planeNormal.z < -0.999) {
        rotationAxis.x = 1;
        sin = rotationAxis.y = rotationAxis.z = 0;
        cos = -1;
    } else if (planeNormal.z < 0.999) {
        rotationAxis = Point::cross(planeNormal, Point(0, 0, 1)).normalize();
        double angle = std::acos(planeNormal.z);
        sin = std::sin(angle);
        cos = std::cos(angle);
    } else {
        sin = rotationAxis.x = rotationAxis.y = 0;
        cos = rotationAxis.z = 1;
    }
}

// we assume that both segments are rotated to clipping plane
void mesh::getSimpleInterfacePolygon(const Segment3D &from, const Segment3D &to, const RotationTo2D &rotation, double maxGap, double maxAngle, SimpleInterfacePolygon &interface)
{
//    Point normal = Point::cross(from.p[2] - from.p[0], from.p[3] - from.p[1]).normalize();
//    if (std::fabs(normal.z) < maxAngle) { // scalar product with vector (0, 0, 1)
//        return;
//    }
//
//    if (std::fabs(from.p[0].z) > maxGap && std::fabs(from.p[1].z) > maxGap && std::fabs(from.p[2].z) > maxGap && std::fabs(from.p[3].z) > maxGap) {
//        return;
//    }
//
//    printf("FROM SEGMENT\n");
//    for (int i = 0; i < from.points; ++i) {
//        printf("%+f %+f %+f\n", from.p[i].x, from.p[i].y, from.p[i].z);
//    }
//
//    double eps = 1e-10;
//    enum class status { in, out, on, processed };
//
//    auto crossPoint = [] (const Point &p0, const Point &p1, const Point &q0, const Point &q1) {
//        Point u = p1 - p0, v = q1 - q0, w = p0 - q0;
//        double t = Point::cross2d(u, w) / Point::cross2d(u, v);
//        return q0 + v * t;
//    };
//
//    std::vector<Point> in, nextin;
//    for (int i = 0; i < from.points; ++i) {
//        in.push_back(from.p[i]);
//    }
//    auto curr = [&] (size_t i) { return (i                ) % in.size(); };
//    auto next = [&] (size_t i) { return (i + 1            ) % in.size(); };
//    auto prev = [&] (size_t i) { return (i - 1 + in.size()) % in.size(); };
//
////    Point line[3] = { (p[1] - p[0]).normalize(), (p[2] - p[1]).normalize(), (p[0] - p[2]).normalize() };
//
//    for (int c = 0; c < 3; ++c) {
//        std::vector<status> status(in.size());
//        for (size_t j = 0; j < in.size(); ++j) {
//            double distance = Point::cross2d(line[c], in[j] - p[c]);
//            status[j] = eps < distance ? status::in : distance < -eps ? status::out : status::on;
//        }
//        for (size_t j = 0; j < in.size(); ++j) {
//            if (status[j] == status::in && status[next(j)] == status::on) {
//                while (status[j = next(j)] == status::on) {
//                    status[j] = status::in;
//                }
//            }
//        }
//        for (size_t j = 0; j < in.size(); ++j) {
//            if (status[j] == status::in && status[prev(j)] == status::on) {
//                while (status[j = prev(j)] == status::on) {
//                    status[j] = status::in;
//                }
//            }
//        }
//        for (size_t j = 0; j < in.size(); ++j) {
//            if (status[j] == status::in && status[prev(j)] == status::out) {
//                nextin.push_back(crossPoint(p[c], p[(c + 1) % 3], in[prev(j)], in[j]));
//                status[prev(j)] = status::processed;
//                for (size_t k = 0; k < in.size(); ++k) {
//                    if (status[curr(j + k)] == status::in || status[curr(j + k)] == status::on) {
//                        nextin.push_back(in[curr(j + k)]);
//                        status[curr(j + k)] = status::processed;
//                    } else {
//                        nextin.push_back(crossPoint(p[c], p[(c + 1) % 3], in[prev(j + k)], in[curr(j + k)]));
//                        status[curr(j + k)] = status::processed;
//                        break;
//                    }
//                }
//            }
//        }
//        if (nextin.size()) {
//            in = nextin;
//            nextin.clear();
//        } else if (in.size() && status.front() != status::in) {
//            in.clear();
//        }
//    }
//        printf("INTERFACE\n");
//        for (size_t j = 0; j < in.size(); ++j) {
//            if (std::fabs(in[prev(j)].x - in[j].x) > 1e-6 || std::fabs(in[prev(j)].y - in[j].y) > 1e-6) {
//                printf("<%f, %f>", in[j].x, in[j].y);
//            }
//        }
//        printf("\n");
}

void mesh::getCommonInterface(const SimpleMesh3D &from, const SimpleMesh3D &to, double maxGap, double maxAngle, std::vector<SimpleInterfaceTriangle> &interface)
{
    auto minmax = [] (const SimpleMesh3D &mesh, esint e) {
        Point min = mesh.coordinates[mesh.nodes[mesh.offset[e]]], max = min;
        for (esint n = mesh.offset[e] + 1; n < mesh.offset[e + 1]; ++n) {
            mesh.coordinates[mesh.nodes[n]].minmax(min, max);
        }
        return std::make_pair(min, max);
    };

    std::vector<Point> emin, emax;
    for (esint e = 0; e < from.esize; ++e) {
        auto [min, max] = minmax(from, e);
        emin.push_back(min);
        emax.push_back(max);
    }

    IntervalTree tree(emin, emax);
    SimpleInterfacePolygon interfacePolygon;

    std::vector<esint> intervals;
    for (esint e = 0; e < to.esize; ++e) {
        auto [min, max] = minmax(to, e);
        interfacePolygon.to.element = e;
        switch (to.epointer[e]->code) {
        case Element::CODE::SQUARE4: {
            Segment3D toSegment(
                    to.coordinates[to.nodes[to.offset[e] + 0]],
                    to.coordinates[to.nodes[to.offset[e] + 1]],
                    to.coordinates[to.nodes[to.offset[e] + 2]],
                    to.coordinates[to.nodes[to.offset[e] + 3]]);
            RotationTo2D rotation(toSegment);
            rotation.rotate(toSegment);
            printf("TO SEGMENT\n");
            for (int i = 0; i < toSegment.points; ++i) {
                printf("%+f %+f %+f\n", toSegment.p[i].x, toSegment.p[i].y, toSegment.p[i].z);
            }

            Point diagonal = (max - (min + max) / 2).normalize();
            diagonal *= maxGap;
            intervals.clear();
            tree.traverse(1, min - diagonal, max + diagonal, intervals);
            for (size_t i = 0; i < intervals.size(); ++i) {
                for (auto p = tree.permutation.cbegin() + tree.begin(intervals[i]); p != tree.permutation.cbegin() + tree.end(intervals[i]); ++p) {
                    interfacePolygon.from.element = *p;
                    switch (from.epointer[*p]->code) {
                    case Element::CODE::SQUARE4: {
                        Segment3D fromSegment(
                                from.coordinates[from.nodes[from.offset[*p] + 0]],
                                from.coordinates[from.nodes[from.offset[*p] + 1]],
                                from.coordinates[from.nodes[from.offset[*p] + 2]],
                                from.coordinates[from.nodes[from.offset[*p] + 3]]);
//                        printf("TOOOO SEGMENT\n");
//                        for (int i = 0; i < fromSegment.points; ++i) {
//                            printf("%+f %+f %+f\n", fromSegment.p[i].x, fromSegment.p[i].y, fromSegment.p[i].z);
//                        }
                        rotation.rotate(fromSegment);
                        getSimpleInterfacePolygon(fromSegment, toSegment, rotation, maxGap, maxAngle, interfacePolygon);
                        for (size_t p = 0; p < interfacePolygon.to.p.size(); ++p) {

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
        break;
    }

//    if (info::ecf->output.debug) {
//        std::vector<Point> toPoints, fromPoints;
//        std::vector<esint> toElements, fromElements;
//        std::vector<esint> toOffsets = { 0 }, fromOffsets = { 0};
//        for (size_t i = 0; i < interface.size(); ++i) {
//            auto add = [] (const SimpleMesh2D &mesh, esint e, double t1, double t2, std::vector<Point> &points, std::vector<esint> &elements, std::vector<esint> &offsets) {
//                LinePV line(mesh.coordinates[mesh.nodes[mesh.offset[e]]], mesh.coordinates[mesh.nodes[mesh.offset[e] + 1]]);
//                elements.push_back(points.size());
//                points.push_back(line.p + line.v * t1);
//                elements.push_back(points.size());
//                points.push_back(line.p + line.v * t2);
//                offsets.push_back(elements.size());
//            };
//
//            add(to, interface[i].to.element, interface[i].to.begin, interface[i].to.end, toPoints, toElements, toOffsets);
//            add(from, interface[i].from.element, interface[i].from.begin, interface[i].from.end, fromPoints, fromElements, fromOffsets);
//        }
//
//        DebugOutput::linearFaces("common_interface_from", fromPoints, fromElements, fromOffsets);
//        DebugOutput::linearFaces("common_interface_to", toPoints, toElements, toOffsets);
//    }
}

void mesh::nonUniformMapping(std::vector<SimpleInterfaceTriangle> &interface, const SimpleMesh3D &from, const std::vector<double> &dataFrom, const SimpleMesh3D &to, std::vector<double> &dataTo)
{
    for (size_t i = 0; i < interface.size(); ++i) {
        printf("FROM %3d %.3f %.3f TO %3d %.3f %.3f\n", interface[i].from.element, interface[i].from.begin, interface[i].from.end, interface[i].to.element, interface[i].to.begin, interface[i].to.end);
    }
}


