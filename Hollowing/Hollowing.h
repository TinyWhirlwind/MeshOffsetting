#include "CMeshO.h"
#include "Tolerance.h"

#include <wrap/io_trimesh/export_ply.h>
#include <wrap/io_trimesh/import_obj.h>
#include <vcg/complex/allocate.h>
#include <vcg/complex/algorithms/update/topology.h>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include <openvdb/openvdb.h>
#include <openvdb/tools/Composite.h>
#include <openvdb/tools/FastSweeping.h>
#include <openvdb/tools/LevelSetRebuild.h>
#include <openvdb/tools/MeshToVolume.h>
#include <openvdb/tools/Morphology.h>
#include <openvdb/tools/VolumeToMesh.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <memory>
#include <queue>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace meshoffsetting;

struct HollowingConfig
{
    Scalarm min_thickness = 2.0;
    Scalarm quality = 0.5;
    Scalarm closing_distance = 0.5;
    bool enabled = true;
};

struct VoxelGrid
{
    openvdb::FloatGrid grid;

    explicit VoxelGrid(openvdb::FloatGrid&& g)
        : grid(std::move(g))
    {
    }

    explicit VoxelGrid(const openvdb::FloatGrid& g)
        : grid(g)
    {
    }
};

struct VoxelGridDeleter
{
    void operator()(VoxelGrid* ptr) const
    {
        delete ptr;
    }
};

using VoxelGridPtr = std::unique_ptr<VoxelGrid, VoxelGridDeleter>;

struct Interior
{
    CMeshO mesh;
    VoxelGridPtr gridptr;

    double iso_surface = 0.0;
    double thickness = 0.0;
    double full_narrowb = 2.0;
};

struct InteriorDeleter
{
    void operator()(Interior* ptr) const
    {
        delete ptr;
    }
};

using InteriorPtr = std::unique_ptr<Interior, InteriorDeleter>;

using Transform3d =
Eigen::Transform<double, 3, Eigen::Affine, Eigen::DontAlign>;

using MeshComponent = std::vector<std::size_t>;

class MeshToGridParams
{
    Scalarm m_voxel_scale = 1.0f;
    Scalarm m_exteriorBandWidth = 3.0f;
    Scalarm m_interiorBandWidth = 3.0f;
    std::function<bool(int)> m_statusfn;

public:
    MeshToGridParams& voxel_scale(Scalarm value)
    {
        m_voxel_scale = value;
        return *this;
    }

    MeshToGridParams& exterior_bandwidth(Scalarm value)
    {
        m_exteriorBandWidth = value;
        return *this;
    }

    MeshToGridParams& interior_bandwidth(Scalarm value)
    {
        m_interiorBandWidth = value;
        return *this;
    }

    MeshToGridParams& statusfn(std::function<bool(int)> fn)
    {
        m_statusfn = std::move(fn);
        return *this;
    }

    Scalarm voxel_scale() const noexcept
    {
        return m_voxel_scale;
    }

    Scalarm exterior_bandwidth() const noexcept
    {
        return m_exteriorBandWidth;
    }

    Scalarm interior_bandwidth() const noexcept
    {
        return m_interiorBandWidth;
    }

    const std::function<bool(int)>& statusfn() const noexcept
    {
        return m_statusfn;
    }
};

class TriangleMeshDataAdapter
{
public:
    const CMeshO& mesh;
    const MeshComponent& faceIds;
    Transform3d trafo;

    std::size_t polygonCount() const
    {
        return faceIds.size();
    }

    std::size_t pointCount() const
    {
        return mesh.vert.size();
    }

    std::size_t vertexCount(std::size_t) const
    {
        return 3;
    }

    void getIndexSpacePoint(
        std::size_t polygonIndex,
        std::size_t vertexIndex,
        openvdb::Vec3d& pos) const
    {
        const CFaceO& face = mesh.face[faceIds[polygonIndex]];
        const CVertexO* vertex = face.V(vertexIndex);

        const Eigen::Vector3d point(
            vertex->P()[0],
            vertex->P()[1],
            vertex->P()[2]);

        const Eigen::Vector3d transformed = trafo * point;
        pos = openvdb::Vec3d(
            transformed.x(),
            transformed.y(),
            transformed.z());
    }

    TriangleMeshDataAdapter(
        const CMeshO& sourceMesh,
        const MeshComponent& componentFaceIds,
        const Transform3d& transform)
        : mesh(sourceMesh)
        , faceIds(componentFaceIds)
        , trafo(transform)
    {
    }
};

double its_volume(
    const CMeshO& mesh,
    const MeshComponent* faceIds = nullptr)
{
    const std::size_t count =
        faceIds ? faceIds->size() : mesh.face.size();

    const CFaceO* referenceFace = nullptr;

    for (std::size_t i = 0; i < count; ++i) {
        const std::size_t faceIndex = faceIds ? (*faceIds)[i] : i;
        const CFaceO& face = mesh.face[faceIndex];

        if (!face.IsD()) {
            referenceFace = &face;
            break;
        }
    }

    if (!referenceFace)
        return 0.0;

    const Point3m reference = referenceFace->P(0);
    double volume = 0.0;

    for (std::size_t i = 0; i < count; ++i) {
        const std::size_t faceIndex = faceIds ? (*faceIds)[i] : i;
        const CFaceO& face = mesh.face[faceIndex];

        if (face.IsD())
            continue;

        const Point3m u = face.P(1) - face.P(0);
        const Point3m v = face.P(2) - face.P(0);
        const Point3m cross = u ^ v;

        volume += double(cross * (face.P(0) - reference)) / 6.0;
    }

    return volume;
}

Scalarm get_voxel_scale(
    double meshVolume,
    const HollowingConfig& hc = {})
{
    static constexpr Scalarm MIN_SAMPLES_IN_WALL = 3.5f;
    static constexpr Scalarm MAX_OVERSAMPL = 8.0f;
    static constexpr Scalarm UNIT_VOLUME = 500000.0f;

    const Scalarm divider =
        std::max(1.0, meshVolume / UNIT_VOLUME);

    const Scalarm minOversampling =
        std::max(MIN_SAMPLES_IN_WALL / hc.min_thickness, Scalarm(1));

    const Scalarm maxOversampling =
        std::max(minOversampling, MAX_OVERSAMPL / divider);

    const Scalarm voxelScale =
        minOversampling +
        (maxOversampling - minOversampling) * hc.quality;

    std::cout << "Hollowing: max oversampling: "
        << maxOversampling << '\n';
    std::cout << "Hollowing: voxel scale: "
        << voxelScale << '\n';
    std::cout << "Hollowing: mesh volume: "
        << meshVolume << '\n';

    return voxelScale;
}

std::vector<MeshComponent> split_mesh(CMeshO& mesh)
{
    // This writes FaceFace adjacency into mesh, but does not copy its geometry.
    vcg::tri::UpdateTopology<CMeshO>::FaceFace(mesh);

    const std::size_t faceCount = mesh.face.size();

    std::unordered_map<const CFaceO*, std::size_t> faceIndex;
    faceIndex.reserve(faceCount);

    for (std::size_t i = 0; i < faceCount; ++i) {
        if (!mesh.face[i].IsD())
            faceIndex.emplace(&mesh.face[i], i);
    }

    std::vector<unsigned char> visited(faceCount, 0);
    std::vector<MeshComponent> components;

    for (std::size_t seed = 0; seed < faceCount; ++seed) {
        if (mesh.face[seed].IsD() || visited[seed])
            continue;

        MeshComponent component;
        std::queue<std::size_t> pending;

        visited[seed] = 1;
        pending.push(seed);

        while (!pending.empty()) {
            const std::size_t faceId = pending.front();
            pending.pop();

            component.push_back(faceId);

            const CFaceO& face = mesh.face[faceId];

            for (int edge = 0; edge < 3; ++edge) {
                const CFaceO* neighbor = face.FFp(edge);
                if (!neighbor || neighbor->IsD())
                    continue;

                const auto it = faceIndex.find(neighbor);
                if (it == faceIndex.end() || visited[it->second])
                    continue;

                visited[it->second] = 1;
                pending.push(it->second);
            }
        }

        components.emplace_back(std::move(component));
    }

    return components;
}

VoxelGridPtr make_voxelgrid(openvdb::FloatGrid&& grid)
{
    return VoxelGridPtr(new VoxelGrid(std::move(grid)));
}

VoxelGridPtr make_voxelgrid(const openvdb::FloatGrid& grid)
{
    return VoxelGridPtr(new VoxelGrid(grid));
}

float get_voxel_scale(const VoxelGrid& vgrid)
{
    try {
        return vgrid.grid.metaValue<float>("voxel_scale");
    }
    catch (...) {
        return 1.0f;
    }
}

VoxelGridPtr mesh_to_grid(
    CMeshO& mesh,
    const MeshToGridParams& params = {})
{
    if (mesh.vert.empty() || mesh.face.empty())
        return {};

    const double voxelScale = params.voxel_scale();
    if (!(voxelScale > 0.0) || !std::isfinite(voxelScale))
        return {};

    openvdb::initialize();

    auto components = split_mesh(mesh);

    auto it = std::remove_if(
        components.begin(),
        components.end(),
        [&mesh](const MeshComponent& component) {
            const double volume = its_volume(mesh, &component);
            return !std::isfinite(volume) ||
                volume <= double(kScalarTolerance);
        });

    components.erase(it, components.end());

    // Match the original fallback: if all components were filtered,
    // try voxelizing all non-deleted faces together.
    if (components.empty()) {
        MeshComponent allFaces;
        allFaces.reserve(mesh.face.size());

        for (std::size_t i = 0; i < mesh.face.size(); ++i) {
            if (!mesh.face[i].IsD())
                allFaces.push_back(i);
        }

        if (allFaces.empty())
            return {};

        components.emplace_back(std::move(allFaces));
    }

    Transform3d trafo = Transform3d::Identity();
    trafo.prescale(voxelScale);

    auto voxelize = [&mesh, &params, &trafo](
        const MeshComponent& component)
        {
            return openvdb::tools::meshToVolume<openvdb::FloatGrid>(
                TriangleMeshDataAdapter{ mesh, component, trafo },
                openvdb::math::Transform{},
                params.exterior_bandwidth(),
                params.interior_bandwidth());
        };

    std::vector<openvdb::FloatGrid::Ptr> subgrids(components.size());

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) if(components.size() > 1)
#endif
    for (std::ptrdiff_t i = 0;
        i < static_cast<std::ptrdiff_t>(components.size());
        ++i) {
        const std::size_t index = static_cast<std::size_t>(i);
        subgrids[index] = voxelize(components[index]);
    }

    // Merge sequentially; each worker above writes to a separate grid.
    openvdb::FloatGrid::Ptr grid;

    for (auto& subgrid : subgrids) {
        if (!subgrid)
            continue;

        if (grid)
            openvdb::tools::csgUnion(*grid, *subgrid);
        else
            grid = std::move(subgrid);
    }

    if (!grid)
        return {};

    // Restore world-space dimensions after sampling at voxelScale.
    grid->transform().preScale(1.0 / voxelScale);
    grid->insertMeta(
        "voxel_scale",
        openvdb::FloatMetadata(float(voxelScale)));

    return make_voxelgrid(std::move(*grid));
}

VoxelGridPtr redistance_grid(
    const VoxelGrid& vgrid,
    float iso,
    float exteriorRange,
    float interiorRange)
{
    auto newGrid = openvdb::tools::levelSetRebuild(
        vgrid.grid, iso, exteriorRange, interiorRange);

    if (!newGrid)
        return {};

    auto result = make_voxelgrid(std::move(*newGrid));
    result->grid.insertMeta(*vgrid.grid.deepCopyMeta());

    return result;
}

VoxelGridPtr dilate_grid(
    const VoxelGrid& vgrid,
    float exteriorBandWidth,
    float interiorBandWidth)
{
    constexpr int DILATE_ITERATIONS = 1;

    openvdb::FloatGrid::Ptr newGrid;
    const float scale = get_voxel_scale(vgrid);

    if (interiorBandWidth > 0.0f) {
        newGrid = openvdb::tools::dilateSdf(
            vgrid.grid,
            scale * interiorBandWidth,
            openvdb::tools::NN_FACE_EDGE,
            DILATE_ITERATIONS,
            openvdb::tools::FastSweepingDomain::SWEEP_LESS_THAN_ISOVALUE);
    }

    const openvdb::FloatGrid& arg =
        newGrid ? *newGrid : vgrid.grid;

    if (exteriorBandWidth > 0.0f) {
        newGrid = openvdb::tools::dilateSdf(
            arg,
            scale * exteriorBandWidth,
            openvdb::tools::NN_FACE_EDGE,
            DILATE_ITERATIONS,
            openvdb::tools::FastSweepingDomain::SWEEP_GREATER_THAN_ISOVALUE);
    }

    VoxelGridPtr result;

    if (newGrid)
        result = make_voxelgrid(std::move(*newGrid));
    else
        result = make_voxelgrid(vgrid.grid);

    result->grid.insertMeta(*vgrid.grid.deepCopyMeta());
    return result;
}

CMeshO grid_to_mesh(
    const VoxelGrid& vgrid,
    double isovalue = 0.0,
    double adaptivity = 0.0,
    bool relaxDisorientedTriangles = true)
{
    openvdb::initialize();

    std::vector<openvdb::Vec3s> points;
    std::vector<openvdb::Vec3I> triangles;
    std::vector<openvdb::Vec4I> quads;

    openvdb::tools::volumeToMesh(
        vgrid.grid,
        points,
        triangles,
        quads,
        isovalue,
        adaptivity,
        relaxDisorientedTriangles);

    CMeshO result;

    for (const auto& point : points) {
        vcg::tri::Allocator<CMeshO>::AddVertex(
            result,
            Point3m(point.x(), point.y(), point.z()));
    }

    auto addFace = [&result](int a, int b, int c) {
        const int vertexCount = static_cast<int>(result.vert.size());

        if (a < 0 || b < 0 || c < 0 ||
            a >= vertexCount || b >= vertexCount || c >= vertexCount)
            return;

        vcg::tri::Allocator<CMeshO>::AddFace(
            result,
            &result.vert[a],
            &result.vert[b],
            &result.vert[c]);
        };

    // Keep the winding order used by the original indexed-triangle conversion.
    for (const auto& triangle : triangles)
        addFace(triangle[2], triangle[1], triangle[0]);

    for (const auto& quad : quads) {
        addFace(quad[2], quad[1], quad[0]);
        addFace(quad[3], quad[2], quad[0]);
    }

    result.updateBoxAndNormals();
    return result;
}

InteriorPtr generate_interior(
    const VoxelGrid& vgrid,
    const HollowingConfig& hc)
{
    const double voxelScale = get_voxel_scale(vgrid);
    if (!(voxelScale > 0.0) || !std::isfinite(voxelScale))
        return {};

    const double offset = hc.min_thickness;
    const double closingDistance = hc.closing_distance;

    const float interiorRange =
        1.1f * float(offset + closingDistance);
    float exteriorRange = float(1.0 / voxelScale);
    constexpr float narrowBand = 1.0f;

    auto gridptr =
        dilate_grid(vgrid, exteriorRange, interiorRange);

    if (!gridptr)
        return {};

    double isoSurface = closingDistance;

    if (closingDistance > kScalarTolerance) {
        gridptr = redistance_grid(
            *gridptr,
            float(-(offset + closingDistance)),
            narrowBand,
            narrowBand);

        if (!gridptr)
            return {};

        gridptr = dilate_grid(
            *gridptr,
            float(1.1 * std::ceil(isoSurface)),
            0.0f);

        if (!gridptr)
            return {};

        exteriorRange = float(isoSurface);
    }
    else {
        isoSurface = -offset;
    }

    InteriorPtr interior(new Interior{});
    interior->mesh = grid_to_mesh(*gridptr, isoSurface, 0.0);

    if (interior->mesh.face.empty())
        return {};

    interior->gridptr = std::move(gridptr);
    interior->iso_surface = isoSurface;
    interior->thickness = offset;
    interior->full_narrowb =
        (exteriorRange + narrowBand / float(voxelScale)) / 2.0;

    return interior;
}

InteriorPtr generate_interior(
    CMeshO& mesh,
    const HollowingConfig& hc = {})
{
    if (mesh.vert.empty() || mesh.face.empty())
        return {};

    const double meshVolume =
        std::max(0.0, its_volume(mesh));

    const Scalarm voxelScale =
        get_voxel_scale(meshVolume, hc);

    auto params = MeshToGridParams{}
        .voxel_scale(voxelScale)
        .exterior_bandwidth(3.0f)
        .interior_bandwidth(3.0f);

    auto grid = mesh_to_grid(mesh, params);
    if (!grid)
        return {};

    auto rebuilt = redistance_grid(
        *grid,
        0.0f,
        params.exterior_bandwidth(),
        params.interior_bandwidth());

    if (!rebuilt)
        return {};

    return generate_interior(*rebuilt, hc);
}