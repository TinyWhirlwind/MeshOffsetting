#include "IsosurfaceExtraction.h"
#include "IsosurfaceExtractionDetail.h"
#include "CMeshO.h"
#include "NarrowBandSDF.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <unordered_map>

namespace meshoffsetting
{
    IsosurfaceExtraction::IsosurfaceExtraction(const NarrowBandSDF& field)
        : _impl(std::make_unique<IsosurfaceExtractionImpl>(field))
    {
    }

    IsosurfaceExtraction::~IsosurfaceExtraction() = default;

    void IsosurfaceExtraction::ReconstructDualContouring(CMeshO& output) const
    {
        _impl->ReconstructDualContouring(output);
    }

    void IsosurfaceExtraction::ReconstructSurfaceNets(CMeshO& output) const
    {
        _impl->ReconstructSurfaceNets(output);
    }

    using Impl = IsosurfaceExtractionImpl;
    using IntersectedEdge = Impl::IntersectedEdge;
    using EdgeIntersection = Impl::EdgeIntersection;
    using CellSamples = Impl::CellSamples;
    using VertexPlacement = Impl::VertexPlacement;
    using ContourQuad = Impl::ContourQuad;
    using ContourTriangle = Impl::ContourTriangle;
    std::vector<IntersectedEdge> Impl::CollectIntersectedEdges() const
    {
        std::vector<IntersectedEdge> edges;
        const Scalarm offset = field.GetOffsetDistance();
        const auto collectFromNode = [&](const Point3i& start, Scalarm distance,
                                       const ClosestPointResult* closest0)
        {
            const Scalarm d0 = distance - offset;

            // The positive directions visit each grid edge exactly once.
            for (int axis = 0; axis < 3; ++axis)
            {
                Point3i end = start;
                ++end[axis];

                Scalarm endDistance = 0;
                if (!field.TryGetNodeDistance(end, endDistance))
                {
                    continue;
                }

                const Scalarm d1 = endDistance - offset;
                // Classify nodes exactly on the surface consistently as outside.
                if ((d0 < 0) != (d1 < 0))
                {
                    const auto* closest1 = closest0 ? field.FindStoredClosestPoint(end) : nullptr;
                    edges.push_back({start, axis, d0, d1, closest0, closest1});
                }
            }
        };

        const bool usedClosestPoints = field.ForEachStoredNodeWithClosestPoint(
            [&](const Point3i& start, const GridNode& node, const ClosestPointResult& closest)
            {
                collectFromNode(start, node.signed_distance, &closest);
            });
        if (!usedClosestPoints)
        {
            field.ForEachIntersectedEdge([&](const Point3i& start, int axis, Scalarm d0, Scalarm d1)
            {
                edges.push_back({start, axis, d0, d1});
            });
        }

        return edges;
    }

    namespace
    {
        int LocalEdge(int a, int b)
        {
            const int axis = std::countr_zero(static_cast<unsigned int>(a ^ b));
            return 4 * axis + ((a >> ((axis + 1) % 3)) & 1) +
                2 * ((a >> ((axis + 2) % 3)) & 1);
        }

        std::array<int, 4> FaceCorners(int axis, int side)
        {
            const int a = side << axis;
            const int u = 1 << ((axis + 1) % 3);
            const int v = 1 << ((axis + 2) % 3);
            return {a, a | u, a | u | v, a | v};
        }

        std::array<int, 4> FaceEdges(int face)
        {
            const auto corners = FaceCorners(face / 2, face % 2);
            return {LocalEdge(corners[0], corners[1]), LocalEdge(corners[1], corners[2]),
                LocalEdge(corners[2], corners[3]), LocalEdge(corners[3], corners[0])};
        }

        Point3i CornerOffset(int corner)
        {
            return Point3i(corner & 1, (corner >> 1) & 1, (corner >> 2) & 1);
        }

        enum class CellContour { Incomplete, SingleLoop, Ambiguous };

        const auto& CellContours()
        {
            static const auto contours = []
            {
                std::array<unsigned int, 6> faceMasks{};
                for (int face = 0; face < 6; ++face)
                {
                    for (const int edge : FaceEdges(face))
                        faceMasks[face] |= 1u << edge;
                }
                std::array<CellContour, 1 << 12> result{};
                for (unsigned int mask = 1; mask < result.size(); ++mask)
                {
                    std::array<unsigned int, 6> faceCuts{};
                    bool incomplete = false;
                    bool alternating = false;
                    for (int face = 0; face < 6; ++face)
                    {
                        faceCuts[face] = mask & faceMasks[face];
                        const int count = std::popcount(faceCuts[face]);
                        incomplete |= (count % 2) != 0;
                        alternating |= count == 4;
                    }
                    if (incomplete)
                        continue;
                    // Non-alternating faces link pairs of cut edges. Follow one loop
                    // to detect cells with separate surface patches.
                    unsigned int connected = 1u << std::countr_zero(mask);
                    unsigned int previous;
                    do
                    {
                        previous = connected;
                        for (const unsigned int cuts : faceCuts)
                            if ((cuts & connected) != 0)
                                connected |= cuts;
                    }
                    while (connected != previous);
                    result[mask] = alternating || connected != mask
                        ? CellContour::Ambiguous : CellContour::SingleLoop;
                }
                return result;
            }();
            return contours;
        }

        struct ContourCell
        {
            Point3i node;
            unsigned int edgeMask = 0;
            int patches = Impl::kNoVertex;
        };

        struct CellPatches
        {
            std::array<int, 12> edgeVertices{};
            std::array<int, 6> alternatingFaces;
            CellPatches() { alternatingFaces.fill(Impl::kNoVertex); }
        };

        struct GridCoordHash
        {
            std::size_t operator()(const Point3i& node) const noexcept
            {
                return (static_cast<std::size_t>(node.X()) * 73856093u) ^
                    (static_cast<std::size_t>(node.Y()) * 19349663u) ^
                    (static_cast<std::size_t>(node.Z()) * 83492791u);
            }
        };

        struct AlternatingFace
        {
            bool aroundEvenCorners = false;
            std::array<Point3m, 2> points;
            int firstVertex = Impl::kNoVertex;

            int Arc(int faceEdge) const
            {
                return ((faceEdge + (aroundEvenCorners ? 1 : 0)) % 4) / 2;
            }
        };

        int CellEdgeIndex(const EdgeIntersection& edge, const Point3i& cell)
        {
            const int u = (edge.axis + 1) % 3;
            const int v = (edge.axis + 2) % 3;
            const int uOffset = edge.start[u] - cell[u];
            const int vOffset = edge.start[v] - cell[v];
            return 4 * edge.axis + uOffset + 2 * vOffset;
        }

        AlternatingFace BuildAlternatingFace(const NarrowBandSDF& field, const Point3i& node, int face)
        {
            const auto corners = FaceCorners(face / 2, face % 2);
            std::array<vcg::Point3d, 4> points;
            std::array<double, 4> values;
            for (int i = 0; i < 4; ++i)
            {
                const Point3i corner = node + CornerOffset(corners[i]);
                Scalarm distance;
                if (!field.TryGetNodeDistance(corner, distance))
                    throw std::runtime_error("DualContouring could not read an alternating grid face");
                values[i] = distance - field.GetOffsetDistance();
                points[i] = vcg::Point3d::Construct(field.GridNodePosition(corner));
            }
            AlternatingFace result;
            result.aroundEvenCorners = values[0] * values[2] < values[1] * values[3];
            const auto crossing = [&](int a, int b)
            {
                const double t = std::clamp(values[a] / (values[a] - values[b]),
                    Impl::kInteriorFraction, 1 - Impl::kInteriorFraction);
                return points[a] + (points[b] - points[a]) * t;
            };
            for (int arc = 0; arc < 2; ++arc)
            {
                const int corner = 2 * arc + (result.aroundEvenCorners ? 0 : 1);
                const auto a = crossing(corner, (corner + 3) % 4);
                const auto b = crossing(corner, (corner + 1) % 4);
                result.points[arc] = Point3m::Construct((a + b + points[corner]) / 3.0);
            }
            return result;
        }

        unsigned int ConnectedEdges(unsigned int remaining, const std::array<unsigned int, 12>& links)
        {
            unsigned int pending = 1u << std::countr_zero(remaining);
            unsigned int connected = pending;
            while (pending != 0)
            {
                const int edge = std::countr_zero(pending);
                const unsigned int next = links[edge] & ~connected;
                pending = (pending & (pending - 1)) | next;
                connected |= next;
            }
            return connected;
        }
    }

    int Impl::AppendContourVertex(std::vector<Point3m>& positions, const Point3m& position)
    {
        if (positions.size() == static_cast<std::size_t>(std::numeric_limits<int>::max()))
            throw std::length_error("DualContouring exceeds the mesh vertex limit");
        const auto id = static_cast<int>(positions.size());
        positions.push_back(position);
        return id;
    }

    Point3m Impl::InteriorEdgePoint(const EdgeIntersection& edge, const Point3m& start,
        const Point3m& end)
    {
        const int axis = edge.axis;
        const Scalarm first = start[axis];
        const Scalarm last = end[axis];
        const double margin = (static_cast<double>(last) - first) * Impl::kInteriorFraction;
        const Scalarm lower = std::max(std::nextafter(first, last), static_cast<Scalarm>(first + margin));
        const Scalarm upper = std::min(std::nextafter(last, first), static_cast<Scalarm>(last - margin));
        if (lower > upper)
            throw std::runtime_error("DualContouring could not place a vertex inside a grid edge");
        Point3m position = start;
        position[axis] = std::clamp(edge.position[axis], lower, upper);
        return position;
    }

    void Impl::AppendEdgeTriangle(std::vector<ContourTriangle>& triangles, bool startInside, int a, int b, int c)
    {
        if (!startInside)
            std::swap(b, c);
        triangles.push_back({a, b, c});
    }

    void Impl::AppendEdgeQuad(std::vector<ContourQuad>& quads, bool startInside, int a, int b, int c, int d)
    {
        if (!startInside)
            std::swap(b, d);
        quads.push_back({a, b, c, d});
    }

    void Impl::CellSamples::Add(const EdgeIntersection& sample)
    {
        const Eigen::Vector3d point(static_cast<double>(sample.position.X()) - minimum.X(),
            static_cast<double>(sample.position.Y()) - minimum.Y(),
            static_cast<double>(sample.position.Z()) - minimum.Z());
        if (!useAverage)
        {
            const Eigen::Vector3d normal(sample.normal.X(), sample.normal.Y(), sample.normal.Z());
            normalMatrix.noalias() += normal * normal.transpose();
            rhs += normal * normal.dot(point);
        }
        pointSum += point;
        ++sampleCount;
    }

    Point3m Impl::ClampCellVertex(const CellSamples& samples, const Eigen::Vector3d& position,
        const Eigen::Vector3d& lower, const Eigen::Vector3d& upper)
    {
        const Point3m& minimum = samples.minimum;
        const Point3m& maximum = samples.maximum;
        Point3m vertex;
        for (int axis = 0; axis < 3; ++axis)
        {
            const double width = static_cast<double>(maximum[axis]) - minimum[axis];
            const double margin = Impl::kInteriorFraction * width;
            const double insideLower = std::max(lower[axis], margin);
            const double insideUpper = std::min(upper[axis], width - margin);
            const double coordinate = std::clamp(position[axis], insideLower, insideUpper);
            vertex[axis] = static_cast<Scalarm>(minimum[axis] + coordinate);
        }
        return vertex;
    }

    namespace
    {
        bool PlaceCellVertex(const CellSamples& samples, const NarrowBandSDF& field, Point3m& vertex)
        {
            const Point3m& minimum = samples.minimum;
            const Point3m& maximum = samples.maximum;
            Eigen::Vector3d lower, upper;
            for (int axis = 0; axis < 3; ++axis)
            {
                if (!(minimum[axis] < maximum[axis]))
                    return false;
                // Use bounds that remain strictly inside the cell after conversion to Point3m.
                lower[axis] = static_cast<double>(std::nextafter(minimum[axis], maximum[axis])) - minimum[axis];
                upper[axis] = static_cast<double>(std::nextafter(maximum[axis], minimum[axis])) - minimum[axis];
                if (lower[axis] > upper[axis])
                    return false;
            }

            if (samples.useAverage)
                Impl::PlaceSurfaceNetsVertex(samples, lower, upper, vertex);
            else
                Impl::PlaceDualContouringVertex(samples, field, lower, upper, vertex);
            return true;
        }
    }

    void Impl::BuildIsosurfaceMesh(
        const std::vector<EdgeIntersection>& intersections, CMeshO& output,
        VertexPlacement placement) const
    {
        const std::size_t maxMeshCount = std::numeric_limits<int>::max();
        if (intersections.size() > maxMeshCount / 2)
            throw std::length_error("DualContouring exceeds the mesh face limit");

        using CellRing = std::array<int, 4>;
        std::vector<CellRing> rings;
        rings.reserve(intersections.size());
        std::vector<Point3m> positions;
        std::vector<ContourQuad> quads;
        std::vector<ContourTriangle> triangles;
        const bool useQef = placement == VertexPlacement::Qef;
        std::vector<ContourCell> cells;
        cells.reserve(intersections.size());
        std::unordered_map<Point3i, int, GridCoordHash> cellIds;
        cellIds.reserve(intersections.size());
        std::vector<CellPatches> patches;
        std::vector<AlternatingFace> alternatingFaces;

        // Build one ring of four cells per edge and accumulate the QEFs.
        {
            std::vector<CellSamples> qefs;
            qefs.reserve(intersections.size());
            const Point3i cellCount = field.GetGridSize() - Point3i(1, 1, 1);
            for (const EdgeIntersection& sample : intersections)
            {
                Point3i u(0, 0, 0), v(0, 0, 0);
                u[(sample.axis + 1) % 3] = 1;
                v[(sample.axis + 2) % 3] = 1;
                // Counterclockwise as seen from the positive end of the grid edge.
                const std::array<Point3i, 4> cellNodes = {
                    sample.start - u - v, sample.start - v, sample.start, sample.start - u
                };
                CellRing ring;
                for (int i = 0; i < 4; ++i)
                {
                    const Point3i& node = cellNodes[i];
                    if (node.X() < 0 || node.X() >= cellCount.X() || node.Y() < 0 ||
                        node.Y() >= cellCount.Y() || node.Z() < 0 || node.Z() >= cellCount.Z())
                    {
                        throw std::runtime_error("DualContouring surface reaches the grid boundary");
                    }

                    const auto insertion = cellIds.try_emplace(node, static_cast<int>(cells.size()));
                    // try_emplace reports whether this is the first edge of this cell.
                    if (insertion.second)
                    {
                        if (cells.size() == maxMeshCount)
                            throw std::length_error("DualContouring exceeds the mesh cell limit");
                        cells.push_back({node});
                        qefs.push_back({field.GridNodePosition(node),
                            field.GridNodePosition(node + Point3i(1, 1, 1))});
                        qefs.back().useAverage = !useQef;
                    }
                    const int cellId = insertion.first->second;
                    ring[i] = cellId;
                    cells[cellId].edgeMask |= 1u << CellEdgeIndex(sample, node);
                    qefs[cellId].Add(sample);
                }
                rings.push_back(ring);
            }

            const auto& contourTypes = CellContours();
            std::unordered_map<std::size_t, int> faceIds;
            for (int cellId = 0; cellId < static_cast<int>(cells.size()); ++cellId)
            {
                ContourCell& cell = cells[cellId];
                const CellContour type = contourTypes[cell.edgeMask];
                if (type == CellContour::SingleLoop)
                    continue;
                if (type == CellContour::Incomplete)
                    throw std::runtime_error("DualContouring found incomplete contours on a grid face");

                cell.patches = static_cast<int>(patches.size());
                CellPatches& patch = patches.emplace_back();
                std::array<unsigned int, 12> links{};
                for (int face = 0; face < 6; ++face)
                {
                    const auto faceEdges = FaceEdges(face);
                    std::array<int, 4> cutEdges;
                    int count = 0;
                    for (const int edge : faceEdges)
                        if ((cell.edgeMask & (1u << edge)) != 0)
                            cutEdges[count++] = edge;

                    const auto connect = [&](int a, int b)
                    {
                        links[a] |= 1u << b;
                        links[b] |= 1u << a;
                    };
                    if (count == 2)
                    {
                        connect(cutEdges[0], cutEdges[1]);
                    }
                    else if (count == 4)
                    {
                        const int axis = face / 2;
                        Point3i lower = cell.node;
                        lower[axis] -= (face % 2 == 0);
                        const std::size_t key = 3 * static_cast<std::size_t>(cellIds.at(lower)) + axis;
                        const auto [entry, inserted] = faceIds.try_emplace(key,
                            static_cast<int>(alternatingFaces.size()));
                        if (inserted)
                            alternatingFaces.push_back(BuildAlternatingFace(field, cell.node, face));
                        patch.alternatingFaces[face] = entry->second;
                        const bool even = alternatingFaces[entry->second].aroundEvenCorners;
                        const int start = even ? 1 : 0;
                        connect(cutEdges[start], cutEdges[start + 1]);
                        connect(cutEdges[start + 2], cutEdges[(start + 3) % 4]);
                    }
                }

                // Store one vertex per connected group, placed at its crossing mean.
                CellSamples emptyQef{qefs[cellId].minimum, qefs[cellId].maximum};
                emptyQef.useAverage = true;
                qefs[cellId] = emptyQef;
                int vertex = cellId;
                for (unsigned int remaining = cell.edgeMask; remaining != 0;)
                {
                    const unsigned int group = ConnectedEdges(remaining, links);
                    for (unsigned int edges = group; edges != 0; edges &= edges - 1)
                        patch.edgeVertices[std::countr_zero(edges)] = vertex;
                    remaining &= ~group;
                    if (remaining != 0)
                    {
                        if (qefs.size() == maxMeshCount)
                            throw std::length_error("DualContouring exceeds the mesh vertex limit");
                        vertex = static_cast<int>(qefs.size());
                        qefs.push_back(emptyQef);
                    }
                }
            }

            if (!patches.empty())
            {
                for (std::size_t i = 0; i < rings.size(); ++i)
                {
                    const auto& sample = intersections[i];
                    for (const int cellId : rings[i])
                    {
                        const ContourCell& cell = cells[cellId];
                        if (cell.patches == Impl::kNoVertex)
                            continue;
                        const int edge = CellEdgeIndex(sample, cell.node);
                        qefs[patches[cell.patches].edgeVertices[edge]].Add(sample);
                    }
                }
            }

            positions.resize(qefs.size());
            const int count = static_cast<int>(qefs.size());
            int failedCells = 0;
#pragma omp parallel for if(count >= 256) reduction(+:failedCells) schedule(static)
            for (int i = 0; i < count; ++i)
            {
                if (!PlaceCellVertex(qefs[i], field, positions[i]))
                    ++failedCells;
            }

            if (failedCells != 0)
                throw std::runtime_error("DualContouring could not place a vertex inside a cell");

            for (const auto& [key, faceId] : faceIds)
            {
                const int axis = static_cast<int>(key % 3);
                const ContourCell& lower = cells[key / 3];
                Point3i upperNode = lower.node;
                ++upperNode[axis];
                const ContourCell& upper = cells[cellIds.at(upperNode)];
                const auto lowerEdges = FaceEdges(2 * axis + 1);
                const auto upperEdges = FaceEdges(2 * axis);
                const auto& lowerVertices = patches[lower.patches].edgeVertices;
                const auto& upperVertices = patches[upper.patches].edgeVertices;
                // Edges 0 and 2 always represent different arcs on this face.
                const bool sameDualEdge = lowerVertices[lowerEdges[0]] == lowerVertices[lowerEdges[2]] &&
                    upperVertices[upperEdges[0]] == upperVertices[upperEdges[2]];
                if (useQef || sameDualEdge)
                {
                    AlternatingFace& face = alternatingFaces[faceId];
                    face.firstVertex = AppendContourVertex(positions, face.points[0]);
                    AppendContourVertex(positions, face.points[1]);
                }
            }
        }

        cellIds.clear();

        // Construct polygons first around each crossed grid edge.
        quads.reserve(intersections.size());
        for (std::size_t i = 0; i < intersections.size(); ++i)
        {
            const EdgeIntersection& sample = intersections[i];
            const CellRing& cellRing = rings[i];
            CellRing cellVertices = cellRing;
            std::array<int, 4> faceVertices{Impl::kNoVertex, Impl::kNoVertex, Impl::kNoVertex, Impl::kNoVertex};
            bool splitsFace = false;
            for (int j = 0; j < 4; ++j)
            {
                const ContourCell& cell = cells[cellRing[j]];
                if (cell.patches == Impl::kNoVertex)
                    continue;
                const CellPatches& patch = patches[cell.patches];
                const int edge = CellEdgeIndex(sample, cell.node);
                cellVertices[j] = patch.edgeVertices[edge];
                const int faceAxis = (sample.axis + 1 + j % 2) % 3;
                const int face = 2 * faceAxis + (j < 2 ? 1 : 0);
                const int faceId = patch.alternatingFaces[face];
                if (faceId != Impl::kNoVertex && alternatingFaces[faceId].firstVertex != Impl::kNoVertex)
                {
                    const auto edges = FaceEdges(face);
                    const int edgeOnFace = static_cast<int>(std::find(edges.begin(), edges.end(), edge) - edges.begin());
                    const int arc = alternatingFaces[faceId].Arc(edgeOnFace);
                    faceVertices[j] = alternatingFaces[faceId].firstVertex + arc;
                    splitsFace = true;
                }
            }

            if (!useQef && !splitsFace)
            {
                AppendSurfaceNetsFace(sample, cellVertices, quads);
                continue;
            }

            if (splitsFace)
            {
                Point3i endNode = sample.start;
                ++endNode[sample.axis];
                const Point3m startPoint = field.GridNodePosition(sample.start);
                const Point3m endPoint = field.GridNodePosition(endNode);
                // Distinct arcs on a checkerboard face must not share the same dual edge.
                const Point3m edgePoint = InteriorEdgePoint(sample, startPoint, endPoint);
                const int edgeVertex = AppendContourVertex(positions, edgePoint);
                for (int j = 0; j < 4; ++j)
                {
                    const int next = (j + 1) % 4;
                    const int faceVertex = faceVertices[j];
                    if (faceVertex != Impl::kNoVertex)
                    {
                        AppendEdgeQuad(quads, sample.startInside, edgeVertex, cellVertices[j],
                            faceVertex, cellVertices[next]);
                    }
                    else
                    {
                        AppendEdgeTriangle(triangles, sample.startInside, edgeVertex, cellVertices[j], cellVertices[next]);
                    }
                }
                continue;
            }

            AppendDualContouringFaces(field, sample, cellVertices, positions, quads, triangles);
        }

        const std::size_t triangleCount = 2 * quads.size() + triangles.size();
        if (positions.size() > maxMeshCount || triangleCount > maxMeshCount)
            throw std::length_error("DualContouring exceeds the mesh size limit");

        CMeshO mesh;
        vcg::tri::Allocator<CMeshO>::AddVertices(mesh, positions.size());
        for (std::size_t i = 0; i < positions.size(); ++i)
            mesh.vert[i].P() = positions[i];
        vcg::tri::Allocator<CMeshO>::AddFaces(mesh, triangleCount);
        std::size_t nextFace = 0;
        const auto writeTriangle = [&](int a, int b, int c)
        {
            CFaceO& face = mesh.face[nextFace++];
            face.V(0) = &mesh.vert[a];
            face.V(1) = &mesh.vert[b];
            face.V(2) = &mesh.vert[c];
        };
        // CMeshO stores triangles. Triangulate each quad along its 0-2 diagonal.
        for (const auto& quad : quads)
        {
            writeTriangle(quad[0], quad[1], quad[2]);
            writeTriangle(quad[0], quad[2], quad[3]);
        }
        for (const auto& triangle : triangles)
            writeTriangle(triangle[0], triangle[1], triangle[2]);
        mesh.updateBoxAndNormals();
        swap(output, mesh);
    }

}
