
#ifndef SRC_MESH_ALGORITHMS_ALGORITHMS_H_
#define SRC_MESH_ALGORITHMS_ALGORITHMS_H_

#include "basis/containers/point.h"
#include "mesh/element.h"

namespace espreso {

struct LineP2 {
    Point p0, p1;

    LineP2(const Point &p0, const Point &p1):
        p0(p0),
        p1(p1)
    { }
};

struct LinePV {
    Point p, v;

    LinePV(const Point &p0, const Point &p1):
        p(p0),
        v(p1 - p0)
    { }
};

struct LinePVN {
    Point p, v, n;

    LinePVN(const Point &p0, const Point &p1):
        p(p0),
        v(p1 - p0),
        n(-v.y, v.x, 0)
    {
        n.normalize();
    }

    LinePVN(const LineP2 &line): LinePVN(line.p0, line.p1) {}
};

struct Segment3D {
    int points;
    Point p[4];

    Segment3D(const Segment3D &other) = default;

    Segment3D(const Point &p0, const Point &p1, const Point &p2):
        points(3), p{p0, p1, p2, p2}
    { }

    Segment3D(const Point &p0, const Point &p1, const Point &p2, const Point &p3):
        points(4), p{p0, p1, p2, p3}
    { }
};

struct RotationTo2D {
    Point planeNormal;
    Point rotationAxis;
    double cos, sin;

    RotationTo2D(const Segment3D &segment);

    void rotate(Segment3D &segment)
    {
        for (int i = 0; i < 4; ++i) {
            segment.p[i].rodrigues(rotationAxis, cos, sin);
        }
    }
};

struct SimpleMesh2D {
    esint esize, nsize;
    Point *coordinates;
    esint *offset;
    esint *nodes;
    Element **epointer;

    SimpleMesh2D(esint esize, esint nsize, Point *coordinates, esint *offset, esint *nodes, Element **epointer)
    : esize(esize), nsize(nsize), coordinates(coordinates), offset(offset), nodes(nodes), epointer(epointer) {}
};

struct SimpleMesh3D {
    esint esize, nsize;
    Point *coordinates;
    esint *offset;
    esint *nodes;
    Element **epointer;

    SimpleMesh3D(esint esize, esint nsize, Point *coordinates, esint *offset, esint *nodes, Element **epointer)
    : esize(esize), nsize(nsize), coordinates(coordinates), offset(offset), nodes(nodes), epointer(epointer) {}
};

struct SimpleInterfaceLine {
    struct {
        esint element;
        double begin, end;
    } from, to;
};

struct SimpleInterfaceTriangle {
    struct {
        esint element;
        double begin, end;
    } from, to;
};

struct SimpleInterfacePolygon {
    struct {
        esint element;
        std::vector<std::pair<double, double> > p;
    } from, to;
};

namespace mesh {

bool getSimpleInterfaceLine(const LineP2 &from, const LinePVN &to, double maxGap, double maxAngle, SimpleInterfaceLine &interface);
void getSimpleInterfacePolygon(const Segment3D &from, const Segment3D &to, const RotationTo2D &rotation, double maxGap, double maxAngle, SimpleInterfacePolygon &interface);

void getCommonInterface(const SimpleMesh2D &from, const SimpleMesh2D &to, double maxGap, double maxAngle, std::vector<SimpleInterfaceLine> &interface);
void getCommonInterface(const SimpleMesh3D &from, const SimpleMesh3D &to, double maxGap, double maxAngle, std::vector<SimpleInterfaceTriangle> &interface);

void nonUniformMappingFacesToNodes(std::vector<SimpleInterfaceLine> &interface, const SimpleMesh2D &from, const std::vector<double> &dataFrom, const SimpleMesh2D &to, std::vector<double> &dataTo);
void nonUniformMapping(std::vector<SimpleInterfaceTriangle> &interface, const SimpleMesh3D &from, const std::vector<double> &dataFrom, const SimpleMesh3D &to, std::vector<double> &dataTo);

}

}

#endif /* SRC_MESH_ALGORITHMS_ALGORITHMS_H_ */
