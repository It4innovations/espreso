
#include "w.precice.h"

#include "analysis/assembler/structuralmechanics.h"
#include "basis/containers/serializededata.h"
#include "basis/structures/kdtree.h"
#include "esinfo/mpiinfo.h"
#include "esinfo/meshinfo.h"
#include "esinfo/ecfinfo.h"
#include "esinfo/eslog.h"
#include "mesh/store/surfacestore.h"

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
      precice(configuration.solver, std::filesystem::path(info::ecf->ecffile).parent_path().append(configuration.configuration).c_str(), info::mpi::rank, info::mpi::size)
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
};

static void setMesh2D(PreciceWrapper &w)
{
    Point min(1e20, 1e20, 0), max(-1e20, -1e20, 0);

    std::unordered_map<esint, esint> g2l;

    if (w.configuration.mesh.size()) {
        size_t size = w.surface->nodes->datatarray().size();

        std::vector<double> coords;
        coords.reserve(info::mesh->dimension * size);
        for (size_t n = 0; n < size; ++n) {
            g2l[w.surface->nodes->datatarray()[n]] = n;
            const Point &p = info::mesh->nodes->coordinates->datatarray()[w.surface->nodes->datatarray()[n]];
            p.minmax(min, max);
            coords.push_back(p.x);
            coords.push_back(p.y);
        }
        w.mesh[w.configuration.mesh].ids.resize(size);
        w.precice.setMeshVertices(w.configuration.mesh, coords, w.mesh[w.configuration.mesh].ids);

        std::vector<precice::VertexID> edges;
        for (auto e = w.surface->elements->cbegin(); e != w.surface->elements->cend(); ++e) {
            for (auto n = e->begin(); n != e->end(); ++n) {
                edges.push_back(g2l[*n]);
            }
        }
         w.precice.setMeshEdges(w.configuration.mesh, edges);
    }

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
             coords.push_back(c.x);
             coords.push_back(c.y);
         }
         w.mesh[w.configuration.centers].ids.resize(size);
         w.precice.setMeshVertices(w.configuration.centers, coords, w.mesh[w.configuration.centers].ids);
     }


     for (auto data = w.configuration.exchange.cbegin(); data != w.configuration.exchange.cend(); ++data) {
         if (data->second.direct) { // we need to modify PreCICE to allow more meshes for direct coupling
             min += (min - max) * .02;
             max += (max - min) * .02;
             w.precice.setMeshAccessRegion(data->first, std::vector<double>{ min.x, max.x, min.y, max.y });
         }
     }
}

static void getMesh2D(PreciceWrapper &w)
{
    PreciceWrapper::Mesh *nodes = nullptr;
    PreciceWrapper::Mesh *centers = nullptr;

    for (auto data = w.configuration.exchange.cbegin(); data != w.configuration.exchange.cend(); ++data) {
        if (data->second.direct) {
            w.mesh[data->first].ids.resize(w.precice.getMeshVertexSize(data->first));
            w.mesh[data->first].buffer.resize(w.mesh[data->first].ids.size() * 2);
            w.precice.getMeshVertexIDsAndCoordinates(data->first, w.mesh[data->first].ids, w.mesh[data->first].buffer);

            if (data->second.centers) {
                if (centers != nullptr) eslog::error("only one center mesh can be set.\n");
                centers = &w.mesh[data->first];
            } else {
                if (nodes != nullptr) eslog::error("only one node mesh can be set.\n");
                nodes = &w.mesh[data->first];
            }
        }
    }

    if (nodes) {
        std::vector<Point> my;
        std::vector<Point> other;

        for (auto n = w.surface->nodes->datatarray().begin(); n != w.surface->nodes->datatarray().end(); ++n) {
            my.push_back(info::mesh->nodes->coordinates->datatarray()[*n]);
        }

        for (size_t i = 0; i < nodes->ids.size(); ++i) {
            switch (info::mesh->dimension) {
            case 2: other.push_back(Point(nodes->buffer[2 * i], nodes->buffer[2 * i + 1], 0)); break;
            case 3: other.push_back(Point(nodes->buffer[3 * i], nodes->buffer[3 * i + 1], nodes->buffer[3 * i + 2])); break;
            }
        }

        KDTree tree(other);

        std::vector<precice::VertexID> perm;
        for (size_t n = 0; n < my.size(); ++n) {
            size_t p = tree.find(my[n], 1e-3);
            if (p < other.size()) {
                 perm.push_back(p);
            } else {
                 perm.push_back(0); // dummy that will be zeroed
                 nodes->empty.push_back(n);
	    }
        }
        nodes->ids.swap(perm);
    }

    if (centers) {
        std::vector<Point> my;
        std::vector<Point> other;

        for (auto e = w.surface->elements->cbegin(); e != w.surface->elements->cend(); ++e) {
            Point c;
            for (auto n = e->begin(); n != e->end(); ++n) {
                c += info::mesh->nodes->coordinates->datatarray()[*n];
            }
            c /= e->size();
            my.push_back(c);
        }

        for (size_t i = 0; i < centers->ids.size(); ++i) {
            switch (info::mesh->dimension) {
            case 2: other.push_back(Point(centers->buffer[2 * i], centers->buffer[2 * i + 1], 0)); break;
            case 3: other.push_back(Point(centers->buffer[3 * i], centers->buffer[3 * i + 1], centers->buffer[3 * i + 2])); break;
            }
        }

        KDTree tree(other);

        std::vector<precice::VertexID> perm;
        for (size_t n = 0; n < my.size(); ++n) {
            size_t p = tree.find(my[n], 1e-6);
            if (p < other.size()) {
                 perm.push_back(p);
            } else {
                 perm.push_back(0); // dummy that will be zeroed
                 centers->empty.push_back(n);
	    }
        }
        centers->ids.swap(perm);
    }
}

static void setMesh3D(PreciceWrapper &w)
{

}

static void getMesh3D(PreciceWrapper &w)
{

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

    switch (info::mesh->dimension) {
    case 2: setMesh2D(*wrapper); break;
    case 3: setMesh3D(*wrapper); break;
    }

    wrapper->precice.initialize();

    switch (info::mesh->dimension) {
    case 2: getMesh2D(*wrapper); break;
    case 3: getMesh3D(*wrapper); break;
    }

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
