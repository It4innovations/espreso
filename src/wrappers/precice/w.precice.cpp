
#include "w.precice.h"

#include "analysis/assembler/structuralmechanics.h"
#include "basis/containers/serializededata.h"
#include "basis/structures/kdtree.h"
#include "esinfo/mpiinfo.h"
#include "esinfo/meshinfo.h"
#include "esinfo/ecfinfo.h"
#include "esinfo/eslog.h"
#include "mesh/store/surfacestore.h"
#include "mesh/algorithms.h"
#include "output/visualization/debug.h"

#include <filesystem>
#include <unordered_map>

namespace espreso {
NodeData* Precice::displacement = nullptr;
NodeData* Precice::velocity = nullptr;
}

#ifdef HAVE_PRECICE
#include <precice/precice.hpp>

namespace espreso {

struct PreciceWrapper {
    PreciceWrapper(const CouplingConfiguration &configuration)
    : configuration(configuration),
      precice(configuration.solver, std::filesystem::path(info::ecf->ecffile).parent_path().append(configuration.configuration).c_str(), info::mpi::rank, info::mpi::size),
      min(1e20, 1e20, 1e20), max(-1e20, -1e20, -1e20)
    {
        surface = info::mesh->bregion("SURFACE");
    }

    const CouplingConfiguration &configuration;
    precice::Participant precice;

    BoundaryRegionStore *surface;

    struct Mesh {
        std::map<std::string, BoundaryElementData* > data;
        std::vector<precice::VertexID> ids;
        std::vector<precice::VertexID> empty; // nodes/edges that were not set by other participant
        std::vector<double> buffer; // used for exchange other data via PreCICE
    };

    std::map<std::string, Mesh> mesh;
    Point min, max;
};

static void setMesh(PreciceWrapper &w)
{
    std::unordered_map<esint, esint> g2l;

    if (w.configuration.mesh.size()) {
        size_t size = w.surface->nodes->datatarray().size();

        std::vector<double> coords;
        coords.reserve(info::mesh->dimension * size);
        for (size_t n = 0; n < size; ++n) {
            g2l[w.surface->nodes->datatarray()[n]] = n;
            const Point &p = info::mesh->nodes->coordinates->datatarray()[w.surface->nodes->datatarray()[n]];
            p.minmax(w.min, w.max);
            for (int d = 0; d < info::mesh->dimension; ++d) {
                coords.push_back(p[d]);
            }
        }
        w.mesh[w.configuration.mesh].ids.resize(size);
        w.precice.setMeshVertices(w.configuration.mesh, coords, w.mesh[w.configuration.mesh].ids);

        switch (info::mesh->dimension) {
        case 2: {
            std::vector<precice::VertexID> edges;
            for (auto e = w.surface->elements->cbegin(); e != w.surface->elements->cend(); ++e) {
                for (auto n = e->begin(); n != e->end(); ++n) {
                    edges.push_back(g2l[*n]);
                }
            }
             w.precice.setMeshEdges(w.configuration.mesh, edges);
        } break;
        case 3: {
            // TODO:
        } break;
        }
    }
    w.min += (w.min - w.max) * .2;
    w.max += (w.max - w.min) * .2;

     if (w.configuration.centers.size()) {
         size_t size = w.surface->elements->structures();

         std::vector<double> coords;
         coords.reserve(info::mesh->dimension * size);
         for (auto e = w.surface->elements->cbegin(); e != w.surface->elements->cend(); ++e) {
             Point c;
             for (auto n = e->begin(); n != e->end(); ++n) {
                 c += info::mesh->nodes->coordinates->datatarray()[*n];
             }
             c /= e->size();
             for (int d = 0; d < info::mesh->dimension; ++d) {
                 coords.push_back(c[d]);
             }
         }
         w.mesh[w.configuration.centers].ids.resize(size);
         w.precice.setMeshVertices(w.configuration.centers, coords, w.mesh[w.configuration.centers].ids);
     }

     for (auto data = w.configuration.exchange.cbegin(); data != w.configuration.exchange.cend(); ++data) {
         if (data->second.direct) { // we need to modify PreCICE to allow more meshes for direct coupling
             switch (info::mesh->dimension) {
             case 2: w.precice.setMeshAccessRegion(data->first, std::vector<double>{ w.min.x, w.max.x, w.min.y, w.max.y }); break;
             case 3: w.precice.setMeshAccessRegion(data->first, std::vector<double>{ w.min.x, w.max.x, w.min.y, w.max.y, w.min.z, w.max.z }); break;
             }
         }
     }
}

static void getMesh(PreciceWrapper &w)
{
    PreciceWrapper::Mesh *nodes = nullptr;
    PreciceWrapper::Mesh *centers = nullptr;

    double gap = 0, angle = 0;

    for (auto data = w.configuration.exchange.cbegin(); data != w.configuration.exchange.cend(); ++data) {
        if (data->second.direct) {
            w.mesh[data->first].ids.resize(w.precice.getMeshVertexSize(data->first));
            w.mesh[data->first].buffer.resize(w.mesh[data->first].ids.size() * info::mesh->dimension);
            w.precice.getMeshVertexIDsAndCoordinates(data->first, w.mesh[data->first].ids, w.mesh[data->first].buffer);

            if (data->second.centers) {
                if (centers != nullptr) eslog::error("only one center mesh can be set.\n");
                centers = &w.mesh[data->first];
                gap = data->second.gap;
                angle = data->second.angle;
            } else {
                if (nodes != nullptr) eslog::error("only one node mesh can be set.\n");
                nodes = &w.mesh[data->first];
            }
        }
    }

    if (nodes && centers) {
        // compute coupling interface
        std::vector<Point> points;
        std::vector<esint> elements, offsets = { 0 };
        std::vector<Element*> epointers;

        for (size_t i = 0; i < nodes->ids.size(); ++i) {
            switch (info::mesh->dimension) {
            case 2: points.push_back(Point(nodes->buffer[2 * i], nodes->buffer[2 * i + 1], 0)); break;
            case 3: points.push_back(Point(nodes->buffer[3 * i], nodes->buffer[3 * i + 1], nodes->buffer[3 * i + 2])); break;
            }
        }

        KDTree ntree(points);
        std::vector<size_t> closest;
        for (size_t i = 0; i < centers->ids.size(); ++i) {
            Point c;
            switch (info::mesh->dimension) {
            case 2: c = Point(centers->buffer[2 * i], centers->buffer[2 * i + 1], 0); break;
            case 3: c = Point(centers->buffer[3 * i], centers->buffer[3 * i + 1], centers->buffer[3 * i + 2]); break;
            }
            closest.clear();
            // simple but not robust approach!!!
            ntree.getNClosest(c, 4, closest);
            Point cc;
            for (size_t n = 0; n < closest.size(); ++n) {
                elements.push_back(closest[n]);
                cc += points[closest[n]];
                if ((c - (cc / n)).pow() < 1e-8) {
                    break;
                }
            }
            if ((c - (cc / closest.size())).pow() >= 1e-8) {
                eslog::error("surface element not found.\n");
            }
            if (elements.size() - offsets.back() == 4) { // square
                Point &p0 = points[elements[offsets.back() + 0]];
                Point &p1 = points[elements[offsets.back() + 1]];
                Point &p2 = points[elements[offsets.back() + 2]];
                Point &p3 = points[elements[offsets.back() + 3]];
                Point normal = Point::cross(p0 - c, p1 - c).normalize().abs();
                int dirs[2] = { 0, 1 }; // z is the larger
                if (normal.x >= normal.y && normal.x >= normal.z) {
                    dirs[0] = 1; dirs[1] = 2; // x is the larger
                }
                if (normal.y >= normal.x && normal.y >= normal.z) {
                    dirs[1] = 2; // y is the larger
                }
                double angles[4] = {
                        std::atan2((p0 - c)[dirs[0]], (p0 - c)[dirs[1]]),
                        std::atan2((p1 - c)[dirs[0]], (p1 - c)[dirs[1]]),
                        std::atan2((p2 - c)[dirs[0]], (p2 - c)[dirs[1]]),
                        std::atan2((p3 - c)[dirs[0]], (p3 - c)[dirs[1]])};
                int order[4] = { 0, 1, 2, 3 };
                std::sort(order, order + 4, [&] (esint e1, esint e2) { return angles[e1] < angles[e2]; });
                for (int ii = 0; ii < 4; ++ii) {
                    order[ii] = elements[offsets.back() + order[ii]];
                }
                for (int ii = 0; ii < 4; ++ii) {
                    elements[offsets.back() + ii] = order[ii];
                }
            }
            offsets.push_back(elements.size());
        }
        DebugOutput::linearFaces("couping_interface", points, offsets, elements);

        switch (info::mesh->dimension) {
        case 2: {
            SimpleMesh2D from(epointers.size(), points.data(), offsets.data(), elements.data(), epointers.data());
            SimpleMesh2D to(w.surface->elements->structures(), info::mesh->nodes->coordinates->datatarray().data(), w.surface->elements->boundarytarray().data(), w.surface->elements->datatarray().data(), w.surface->epointers->datatarray().data());
            std::vector<SimpleInterfaceLine> interface;
            mesh::getCommonInterface2D(from, to, gap, angle, interface);
        } break;
        case 3: {
            SimpleMesh3D from(epointers.size(), points.data(), offsets.data(), elements.data(), epointers.data());
            SimpleMesh3D to(w.surface->elements->structures(), info::mesh->nodes->coordinates->datatarray().data(), w.surface->elements->boundarytarray().data(), w.surface->elements->datatarray().data(), w.surface->epointers->datatarray().data());
            std::vector<SimpleInterfaceTriangle> interface;
            mesh::getCommonInterface3D(from, to, gap, angle, interface);
        } break;
        }
    }
}

static void readData(PreciceWrapper &w, double dt)
{
    auto read = [&] (const std::string &mesh, const std::string &data, int dim, double scale) {
        w.precice.readData(mesh, data, w.mesh[mesh].ids, dt, w.mesh[mesh].data[data]->data);
        for (size_t i = 0; i < w.mesh[mesh].data[data]->data.size(); ++i) {
            w.mesh[mesh].data[data]->data[i] *= scale;
        }
        for (size_t i = 0; i < w.mesh[mesh].empty.size(); ++i) {
            for (int d = 0; d < dim; ++d) {
               w.mesh[mesh].data[data]->data[dim * w.mesh[mesh].empty[i] + d] = 0;
            }
        }
    };

    auto readDirect = [&] (const std::string &mesh, const std::string &data, int dim, double scale) {
        w.precice.readData(mesh, data, w.mesh[mesh].ids, dt, w.mesh[mesh].buffer);
        for (size_t i = 0; i < w.mesh[mesh].data[data]->data.size(); ++i) {
            w.mesh[mesh].data[data]->data[i] *= scale;
        }
        // mortar mapping
    };

    int dim = info::mesh->dimension;
    for (auto data = w.configuration.exchange.cbegin(); data != w.configuration.exchange.cend(); ++data) {
        if (0 && data->second.direct) { // TODO: mortar mapping
            if (data->second.read.force)    { readDirect(data->first, "Force"   , dim, data->second.scale); }
            if (data->second.read.pressure) { readDirect(data->first, "Pressure",   1, data->second.scale); }
            if (data->second.read.stress)   { readDirect(data->first, "Stress"  , dim, data->second.scale); }
        } else {
            if (data->second.read.force)    { read(data->first, "Force"   , dim, data->second.scale); }
            if (data->second.read.pressure) { read(data->first, "Pressure",   1, data->second.scale); }
            if (data->second.read.stress)   { read(data->first, "Stress"  , dim, data->second.scale); }
        }
    }
}

static void writeData(PreciceWrapper &w)
{
    auto write = [&] (const std::string &mesh, const std::string &data, NodeData *origin, double scale) {
        for (size_t i = 0; i < w.mesh[mesh].ids.size(); ++i) {
            for (int d = 0; d < info::mesh->dimension; ++d) {
                w.mesh[mesh].data[data]->data[i * info::mesh->dimension + d] = scale * origin->data[w.surface->nodes->datatarray()[i] * info::mesh->dimension + d];
            }
        }
        w.precice.writeData(mesh, data, w.mesh[mesh].ids, w.mesh[mesh].data[data]->data);
    };

    for (auto data = w.configuration.exchange.cbegin(); data != w.configuration.exchange.cend(); ++data) {
        if (!data->second.centers) {
            if (data->second.write.displacement) { write(data->first, "Displacement", Precice::displacement, data->second.scale); }
            if (data->second.write.velocity)     { write(data->first, "Velocity"    , Precice::velocity    , data->second.scale); }
        } else {
            // TODO
        }
    }
}

}

#endif

using namespace espreso;

Precice::Precice(const CouplingConfiguration &configuration)
: wrapper(nullptr)
{
    if (!configuration.isactive()) { return; }

#ifdef HAVE_PRECICE
    wrapper = new PreciceWrapper(configuration);

    setMesh(*wrapper);
    wrapper->precice.initialize();
    getMesh(*wrapper);

    auto resize = [&] (const std::string &mesh, const std::string &data, int dim, bool center) {
        BoundaryElementData::Type type = center ? BoundaryElementData::Type::ELEMENTS : BoundaryElementData::Type::NODES;
        NamedData::DataType datatype = dim == 1 ? NamedData::DataType::SCALAR : NamedData::DataType::VECTOR;
        wrapper->mesh[mesh].data[data] = wrapper->surface->appendData(dim, type, datatype, data);
    };

    for (auto data = configuration.exchange.cbegin(); data != configuration.exchange.cend(); ++data) {
        if (data->second.read.force)         { resize(data->first, "Force"       , info::mesh->dimension, data->second.centers); }
        if (data->second.read.pressure)      { resize(data->first, "Pressure"    ,                     1, data->second.centers); }
        if (data->second.read.stress)        { resize(data->first, "Stress"      , info::mesh->dimension, data->second.centers); }
        if (data->second.write.displacement) { resize(data->first, "Displacement", info::mesh->dimension, data->second.centers); }
        if (data->second.write.velocity)     { resize(data->first, "Velocity"    , info::mesh->dimension, data->second.centers); }
    }
#endif
}

Precice::~Precice()
{
    if (wrapper == nullptr) { return; }
#ifdef HAVE_PRECICE
    delete wrapper;
#endif
}

double Precice::timeStep(double dt)
{
    if (wrapper == nullptr) { return dt; }
#ifdef HAVE_PRECICE
    return std::min(dt, wrapper->precice.getMaxTimeStepSize());
#endif
}

bool Precice::requiresWritingCheckpoint()
{
    if (wrapper == nullptr) { return false; }
#ifdef HAVE_PRECICE
    return wrapper->precice.requiresWritingCheckpoint();
#endif
}

bool Precice::requiresReadingCheckpoint()
{
    if (wrapper == nullptr) { return false; }
#ifdef HAVE_PRECICE
    return wrapper->precice.requiresReadingCheckpoint();
#endif
}

void Precice::read(double dt)
{
    if (wrapper == nullptr) { return; }
#ifdef HAVE_PRECICE
    readData(*wrapper, dt);
#endif
}

void Precice::write()
{
    if (wrapper == nullptr) { return; }
#ifdef HAVE_PRECICE
    writeData(*wrapper);
#endif
}

void Precice::advance(double dt)
{
    if (wrapper == nullptr) { return; }
#ifdef HAVE_PRECICE
    wrapper->precice.advance(dt);
#endif
}

void Precice::dummy()
{
    if (wrapper == nullptr) { return; }
#ifdef HAVE_PRECICE
    auto _write = [&] (const std::string &mesh, const std::string &data, int dim) {
        wrapper->mesh[mesh].buffer.resize(wrapper->mesh[mesh].ids.size() * dim, mesh.size() + data.size());
        printf("WRITE: %s:%s = %f\n", mesh.c_str(), data.c_str(), wrapper->mesh[mesh].buffer.front());
        wrapper->precice.writeData(mesh, data, wrapper->mesh[mesh].ids, wrapper->mesh[mesh].buffer);
    };
    auto _read = [&] (const std::string &mesh, const std::string &data, int dim, double dt) {
        wrapper->mesh[mesh].buffer.resize(wrapper->mesh[mesh].ids.size() * dim);
        wrapper->precice.readData(mesh, data, wrapper->mesh[mesh].ids, dt, wrapper->mesh[mesh].buffer);
    };

    while (wrapper->precice.isCouplingOngoing()) {
        if (wrapper->precice.requiresWritingCheckpoint()) {
            // checkpoint
        }
        double dt = wrapper->precice.getMaxTimeStepSize();

        for (auto data = wrapper->configuration.exchange.cbegin(); data != wrapper->configuration.exchange.cend(); ++data) {
            if (data->second.read.force)         { _write(data->first, "Force", info::mesh->dimension); }
            if (data->second.read.pressure)      { _write(data->first, "Pressure", 1); }
            if (data->second.read.stress)        { _write(data->first, "Stress", info::mesh->dimension); }
            if (data->second.write.displacement) { _read(data->first, "Displacement", info::mesh->dimension, dt); }
            if (data->second.write.velocity)     { _read(data->first, "Velocity", info::mesh->dimension, dt); }
        }
        wrapper->precice.advance(dt);

        if (wrapper->precice.requiresReadingCheckpoint()) {
            // checkpoint
        } else {
            // advance
        }
    }
#endif
}
