#include "DualContouring.h"
#include "CMeshO.h"
#include "GridEdgeTriangleIntersection.h"

#include <Eigen/Eigenvalues>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace meshoffsetting
{
    namespace
    {
        constexpr int kNoVertex = -1;
        // Give the envelope a small clearance in grid units before storing float vertices.
        constexpr double kInteriorFraction = 0.01;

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
            int patches = kNoVertex;
        };

        struct CellPatches
        {
            std::array<int, 12> edgeVertices{};
            std::array<int, 6> alternatingFaces;
            CellPatches() { alternatingFaces.fill(kNoVertex); }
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
            int firstVertex = kNoVertex;

            int Arc(int faceEdge) const
            {
                return ((faceEdge + (aroundEvenCorners ? 1 : 0)) % 4) / 2;
            }
        };

        using ContourTriangle = std::array<int, 3>;
        using ContourQuad = std::array<int, 4>;

        int AppendContourVertex(std::vector<Point3m>& positions, const Point3m& position)
        {
            if (positions.size() == static_cast<std::size_t>(std::numeric_limits<int>::max()))
                throw std::length_error("DualContouring exceeds the mesh vertex limit");
            const auto id = static_cast<int>(positions.size());
            positions.push_back(position);
            return id;
        }

        int CellEdgeIndex(const DualContouring::EdgeIntersection& edge, const Point3i& cell)
        {
            const int u = (edge.axis + 1) % 3;
            const int v = (edge.axis + 2) % 3;
            const int uOffset = edge.start[u] - cell[u];
            const int vOffset = edge.start[v] - cell[v];
            return 4 * edge.axis + uOffset + 2 * vOffset;
        }

        Point3m InteriorEdgePoint(const DualContouring::EdgeIntersection& edge, const Point3m& start,
            const Point3m& end)
        {
            const int axis = edge.axis;
            const Scalarm first = start[axis];
            const Scalarm last = end[axis];
            const double margin = (static_cast<double>(last) - first) * kInteriorFraction;
            const Scalarm lower = std::max(std::nextafter(first, last), static_cast<Scalarm>(first + margin));
            const Scalarm upper = std::min(std::nextafter(last, first), static_cast<Scalarm>(last - margin));
            if (lower > upper)
                throw std::runtime_error("DualContouring could not place a vertex inside a grid edge");
            Point3m position = start;
            position[axis] = std::clamp(edge.position[axis], lower, upper);
            return position;
        }

        void AppendEdgeTriangle(std::vector<ContourTriangle>& triangles, bool startInside, int a, int b, int c)
        {
            if (!startInside)
                std::swap(b, c);
            triangles.push_back({a, b, c});
        }

        void AppendEdgeQuad(std::vector<ContourQuad>& quads, bool startInside, int a, int b, int c, int d)
        {
            if (!startInside)
                std::swap(b, d);
            quads.push_back({a, b, c, d});
        }

        double OffsetError(const NarrowBandSDF& field, const Point3m& position)
        {
            Scalarm distance = 0;
            if (!field.QuerySignedDistance(position, distance))
                return std::numeric_limits<double>::infinity();
            return std::abs(static_cast<double>(distance) - field.GetOffsetDistance());
        }

        int ChooseFaceSplit(const NarrowBandSDF& field, const DualContouring::EdgeIntersection& sample,
            const std::array<vcg::Point3d, 4>& vertices, const Point3m& start, const Point3m& end,
            int diagonal, bool bothDiagonalsValid)
        {
            const double edgeLength = static_cast<double>(end[sample.axis]) - start[sample.axis];
            const auto point = vcg::Point3d::Construct(sample.position);
            const auto crossingDistance = [&](int a, int b, int c)
            {
                const vcg::Triangle3<double> triangle(vertices[a], vertices[b], vertices[c]);
                vcg::Point3d nearest;
                double distance = 0;
                vcg::TrianglePointDistance(triangle, point, distance, nearest);
                return distance;
            };

            const int next = (diagonal + 1) % 4;
            const int opposite = (diagonal + 2) % 4;
            const int previous = (diagonal + 3) % 4;
            // Skip distance queries when the default split already follows the edge sample.
            const double gap = std::min(crossingDistance(diagonal, next, opposite),
                crossingDistance(diagonal, opposite, previous));
            if (!(gap > 0.025 * edgeLength))
                return diagonal;

            const auto triangleError = [&](const vcg::Point3d& a, const vcg::Point3d& b, const vcg::Point3d& c)
            {
                return OffsetError(field, Point3m::Construct((a + b + c) / 3.0));
            };
            const auto diagonalError = [&](int a)
            {
                const int b = (a + 1) % 4, c = (a + 2) % 4, d = (a + 3) % 4;
                return std::max(triangleError(vertices[a], vertices[b], vertices[c]),
                    triangleError(vertices[a], vertices[c], vertices[d]));
            };

            double bestError = diagonalError(diagonal);
            if (bothDiagonalsValid)
            {
                const int other = 1 - diagonal;
                const double otherError = diagonalError(other);
                if (otherError < bestError)
                {
                    diagonal = other;
                    bestError = otherError;
                }
            }

            if (bestError > 0.04 * edgeLength)
            {
                const auto edgePoint = vcg::Point3d::Construct(InteriorEdgePoint(sample, start, end));
                double fanError = 0;
                for (int j = 0; j < 4 && fanError < bestError; ++j)
                    fanError = std::max(fanError, triangleError(edgePoint, vertices[j], vertices[(j + 1) % 4]));
                if (fanError < bestError)
                    return kNoVertex;
            }
            return diagonal;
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
                    kInteriorFraction, 1 - kInteriorFraction);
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

    struct DualContouring::CellQef
    {
        Point3m minimum;
        Point3m maximum;
        Eigen::Matrix3d normalMatrix = Eigen::Matrix3d::Zero();
        Eigen::Vector3d rhs = Eigen::Vector3d::Zero();
        Eigen::Vector3d pointSum = Eigen::Vector3d::Zero();
        int sampleCount = 0;
        bool useAverage = false;

        void Add(const EdgeIntersection& sample)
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

        bool Solve(Point3m& vertex, const NarrowBandSDF& field) const
        {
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

            const Eigen::Vector3d massPoint = (pointSum / sampleCount).cwiseMax(lower).cwiseMin(upper);
            // Keep the mass point coordinate along weakly constrained directions.
            constexpr double weakDirectionRatio = 0.01;
            const double eigenvalueTolerance = normalMatrix.trace() * weakDirectionRatio;
            const auto solveActiveSet = [&](int activeSet, Eigen::Vector3d& point)
            {
                Eigen::Vector3d anchor = massPoint;
                Eigen::Matrix3d matrix = normalMatrix;
                std::array<bool, 3> fixed{};
                for (int axis = 0; axis < 3; ++axis, activeSet /= 3)
                {
                    const int constraint = activeSet % 3;
                    if (constraint == 0)
                        continue;
                    fixed[axis] = true;
                    anchor[axis] = constraint == 1 ? lower[axis] : upper[axis];
                    matrix.row(axis).setZero();
                    matrix.col(axis).setZero();
                }

                Eigen::Vector3d residual = rhs - normalMatrix * anchor;
                for (int axis = 0; axis < 3; ++axis)
                    if (fixed[axis])
                        residual[axis] = 0;

                const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(matrix);
                if (solver.info() != Eigen::Success)
                    return false;
                point = anchor;
                for (int i = 0; i < 3; ++i)
                {
                    if (solver.eigenvalues()[i] > eigenvalueTolerance)
                    {
                        const auto direction = solver.eigenvectors().col(i);
                        point += direction * (direction.dot(residual) / solver.eigenvalues()[i]);
                    }
                }
                return point.allFinite() && (point.array() >= lower.array()).all() &&
                    (point.array() <= upper.array()).all();
            };

            Eigen::Vector3d best;
            if (useAverage)
            {
                best = massPoint;
            }
            else if (!solveActiveSet(0, best))
            {
                // The constrained minimum lies on a face, edge, or corner of the inset box.
                const auto error = [&](const Eigen::Vector3d& p) { return p.dot(normalMatrix * p - 2 * rhs); };
                best = massPoint;
                double bestError = error(best);
                for (int activeSet = 1; activeSet < 27; ++activeSet)
                {
                    Eigen::Vector3d candidate;
                    if (!solveActiveSet(activeSet, candidate))
                        continue;
                    const double candidateError = error(candidate);
                    if (candidateError < bestError)
                    {
                        best = candidate;
                        bestError = candidateError;
                    }
                }
            }

            for (int axis = 0; axis < 3; ++axis)
            {
                const double width = static_cast<double>(maximum[axis]) - minimum[axis];
                const double margin = kInteriorFraction * width;
                const double insideLower = std::max(lower[axis], margin);
                const double insideUpper = std::min(upper[axis], width - margin);
                const double coordinate = std::clamp(best[axis], insideLower, insideUpper);
                vertex[axis] = static_cast<Scalarm>(minimum[axis] + coordinate);
            }
            // Dampen only large extrapolations that also miss the target surface.
            const double h = field.GetCellWidth();
            const double maxDisplacement = 0.5 * h;
            if (!useAverage && (best - massPoint).squaredNorm() > maxDisplacement * maxDisplacement)
            {
                const double error = OffsetError(field, vertex);
                if (std::isfinite(error) && error > 0.15 * h)
                {
                    Point3m candidate;
                    for (int axis = 0; axis < 3; ++axis)
                    {
                        const double width = static_cast<double>(maximum[axis]) - minimum[axis];
                        const double margin = kInteriorFraction * width;
                        const double mean = minimum[axis] + std::clamp(massPoint[axis], margin, width - margin);
                        candidate[axis] = static_cast<Scalarm>(0.5 * (vertex[axis] + mean));
                    }
                    if (OffsetError(field, candidate) < error)
                        vertex = candidate;
                }
            }
            return true;
        }
    };

    DualContouring::DualContouring(const NarrowBandSDF& field):
        _nsdf(field),
        _mesh(field.GetMesh())
    {
        _mesh.vert.EnableVFAdjacency();
        _mesh.face.EnableVFAdjacency();
        vcg::tri::UpdateTopology<CMeshO>::VertexFace(_mesh);
        Build();
    }

    void DualContouring::Build()
    {
        const auto edges = CollectIntersectedEdges();
        const Scalarm offset = _nsdf.GetOffsetDistance();
        const auto solve = [&](const IntersectedEdge& edge, EdgeIntersection& intersection)
        {
            CommonTriangle common;
            Point3m point;
            ClosestPointResult closest;
            const bool solvedAnalytically = isSameTriangle(edge, common) &&
                SolveEdgeIntersectionUseAnalyticalSolution(edge, common, point, &closest);
            if (!solvedAnalytically && !SolveEdgeIntersectionUseBisectionSearch(edge, point, &closest))
                return false;
            if (closest.faceId < 0)
                return false;

            vcg::Point3d normal = vcg::Point3d::Construct(point) -
                vcg::Point3d::Construct(closest.closest_point);
            if (offset < 0)
                normal = -normal;
            double length = normal.Norm();
            if (offset == 0 || !(length > 0) || !std::isfinite(length))
            {
                Point3m pseudoNormal;
                if (!_nsdf.TryGetClosestPseudoNormal(closest, pseudoNormal))
                    return false;
                normal = vcg::Point3d::Construct(pseudoNormal);
                length = normal.Norm();
            }
            if (!(length > 0) || !std::isfinite(length))
                return false;

            intersection = {edge.start, edge.axis, point,
                Point3m::Construct(normal / length), edge.d0 < 0};
            return true;
        };

        std::vector<EdgeIntersection> intersections(edges.size());
        std::exception_ptr firstException;
        const auto edgeCount = static_cast<std::ptrdiff_t>(edges.size());
#pragma omp parallel for if(edgeCount >= 256) schedule(guided, 64)
        for (std::ptrdiff_t i = 0; i < edgeCount; ++i)
        {
            try
            {
                if (!solve(edges[i], intersections[i]))
                    intersections[i].axis = -1;
            }
            catch (...)
            {
#pragma omp critical(DualContouringBuildException)
                {
                    if (!firstException)
                        firstException = std::current_exception();
                }
            }
        }
        if (firstException)
            std::rethrow_exception(firstException);

        // Compact failed edges without changing the order of successful intersections.
        std::erase_if(intersections, [](const EdgeIntersection& intersection) { return intersection.axis < 0; });
        _failedIntersections = edges.size() - intersections.size();
        _intersections.swap(intersections);
    }

    const std::vector<DualContouring::EdgeIntersection>& DualContouring::GetIntersections() const
    {
        return _intersections;
    }

    void DualContouring::ReconstructDualContouring(CMeshO& output, VertexPlacement placement, PolygonMesh* polygons) const
    {
        if (_failedIntersections != 0)
            throw std::runtime_error("DualContouring could not resolve " +
                std::to_string(_failedIntersections) + " grid edge intersections");
        ReconstructFromIntersections(_nsdf, _intersections, output, placement, polygons);
    }

    CMeshO DualContouring::ReconstructSurfaceNets()
    {
        std::vector<DualContouring::EdgeIntersection> intersections;
        {
            const auto edges = DualContouring::CollectIntersectedEdges(_nsdf);
            intersections.resize(edges.size());
            constexpr std::ptrdiff_t parallelEdgeThreshold = 16384;
            const auto edgeCount = static_cast<std::ptrdiff_t>(edges.size());
#pragma omp parallel for if(edgeCount >= parallelEdgeThreshold) schedule(static)
            for (std::ptrdiff_t i = 0; i < edgeCount; ++i)
            {
                const auto& edge = edges[i];
                Point3i end = edge.start;
                ++end[edge.axis];
                Point3m point = _nsdf.GridNodePosition(edge.start);
                const auto endPoint = _nsdf.GridNodePosition(end);

                // Edge values are already relative to the requested isovalue.
                const double d0 = edge.d0;
                const double t = d0 / (d0 - edge.d1);
                point[edge.axis] = static_cast<Scalarm>(std::lerp(
                    static_cast<double>(point[edge.axis]), static_cast<double>(endPoint[edge.axis]), t));
                intersections[i] = { edge.start, edge.axis, point, {0, 0, 0}, edge.d0 < 0 };
            }
        }

        CMeshO output;
        DualContouring::ReconstructFromIntersections(_nsdf, intersections, output,
            DualContouring::VertexPlacement::EdgeMean);
        return output;
    }

    void DualContouring::ReconstructFromIntersections(const NarrowBandSDF& field,
        const std::vector<EdgeIntersection>& intersections, CMeshO& output,
        VertexPlacement placement, PolygonMesh* polygons)
    {
        const std::size_t maxMeshCount = std::numeric_limits<int>::max();
        if (intersections.size() > maxMeshCount / 2)
            throw std::length_error("DualContouring exceeds the mesh face limit");

        using CellRing = std::array<int, 4>;
        std::vector<CellRing> rings;
        rings.reserve(intersections.size());
        PolygonMesh contour;
        auto& positions = contour.positions;
        auto& quads = contour.quads;
        auto& triangles = contour.triangles;
        const bool useQef = placement == VertexPlacement::Qef;
        std::vector<ContourCell> cells;
        cells.reserve(intersections.size());
        std::unordered_map<Point3i, int, GridCoordHash> cellIds;
        cellIds.reserve(intersections.size());
        std::vector<CellPatches> patches;
        std::vector<AlternatingFace> alternatingFaces;

        // Build one ring of four cells per edge and accumulate the QEFs.
        {
            std::vector<CellQef> qefs;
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
                CellQef emptyQef{qefs[cellId].minimum, qefs[cellId].maximum};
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
                        if (cell.patches == kNoVertex)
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
                if (!qefs[i].Solve(positions[i], field))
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
            std::array<int, 4> faceVertices{kNoVertex, kNoVertex, kNoVertex, kNoVertex};
            bool splitsFace = false;
            for (int j = 0; j < 4; ++j)
            {
                const ContourCell& cell = cells[cellRing[j]];
                if (cell.patches == kNoVertex)
                    continue;
                const CellPatches& patch = patches[cell.patches];
                const int edge = CellEdgeIndex(sample, cell.node);
                cellVertices[j] = patch.edgeVertices[edge];
                const int faceAxis = (sample.axis + 1 + j % 2) % 3;
                const int face = 2 * faceAxis + (j < 2 ? 1 : 0);
                const int faceId = patch.alternatingFaces[face];
                if (faceId != kNoVertex && alternatingFaces[faceId].firstVertex != kNoVertex)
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
                AppendEdgeQuad(quads, sample.startInside, cellVertices[0], cellVertices[1],
                    cellVertices[2], cellVertices[3]);
                continue;
            }

            Point3i endNode = sample.start;
            ++endNode[sample.axis];
            const Point3m startPoint = field.GridNodePosition(sample.start);
            const Point3m endPoint = field.GridNodePosition(endNode);

            if (splitsFace)
            {
                // Distinct arcs on a checkerboard face must not share the same dual edge.
                const Point3m edgePoint = InteriorEdgePoint(sample, startPoint, endPoint);
                const int edgeVertex = AppendContourVertex(positions, edgePoint);
                for (int j = 0; j < 4; ++j)
                {
                    const int next = (j + 1) % 4;
                    const int faceVertex = faceVertices[j];
                    if (faceVertex != kNoVertex)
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

            const vcg::Point3d bottom = vcg::Point3d::Construct(startPoint);
            const vcg::Point3d top = vcg::Point3d::Construct(endPoint);
            std::array<vcg::Point3d, 4> vertices;
            for (int j = 0; j < 4; ++j)
                vertices[j] = vcg::Point3d::Construct(positions[cellVertices[j]]);

            const double edgeLength = (top - bottom).Norm();
            const double tolerance = 64 * std::numeric_limits<double>::epsilon() *
                edgeLength * edgeLength * edgeLength;
            // A concave corner excludes the diagonal through its two neighbors (Section VI).
            bool diagonal02 = true;
            bool diagonal13 = true;
            for (int j = 0; j < 4 && (diagonal02 || diagonal13); ++j)
            {
                const int previous = (j + 3) % 4;
                const int next = (j + 1) % 4;
                if (IsConcaveEnvelopeVertex(vertices[previous], vertices[j], vertices[next],
                        bottom, top, tolerance))
                {
                    if (j == 0 || j == 2)
                        diagonal13 = false;
                    else
                        diagonal02 = false;
                }
            }

            int diagonalStart = diagonal02 ? 0 : diagonal13 ? 1 : kNoVertex;
            if (diagonalStart != kNoVertex)
                diagonalStart = ChooseFaceSplit(field, sample, vertices, startPoint, endPoint,
                    diagonalStart, diagonal02 && diagonal13);

            if (diagonalStart != kNoVertex)
            {
                const int a = cellVertices[diagonalStart];
                const int b = cellVertices[(diagonalStart + 1) % 4];
                const int c = cellVertices[(diagonalStart + 2) % 4];
                const int d = cellVertices[(diagonalStart + 3) % 4];
                AppendEdgeQuad(quads, sample.startInside, a, b, c, d);
            }
            else
            {
                const Point3m edgePoint = InteriorEdgePoint(sample, startPoint, endPoint);
                const int edgeVertex = AppendContourVertex(positions, edgePoint);
                for (int j = 0; j < 4; ++j)
                {
                    const int next = (j + 1) % 4;
                    AppendEdgeTriangle(triangles, sample.startInside, edgeVertex, cellVertices[j], cellVertices[next]);
                }
            }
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
        if (polygons)
            *polygons = std::move(contour);
    }

    bool DualContouring::IsConcaveEnvelopeVertex(const vcg::Point3d& previous, const vcg::Point3d& vertex,
        const vcg::Point3d& next, const vcg::Point3d& bottom, const vcg::Point3d& top, double tolerance)
    {
        const double topSide = (vertex - top) * ((previous - top) ^ (next - top));
        const double bottomSide = (vertex - bottom) * ((next - bottom) ^ (previous - bottom));
        // Treat a numerically uncertain side test conservatively.
        return topSide <= tolerance || bottomSide <= tolerance;
    }

    std::vector<DualContouring::IntersectedEdge> DualContouring::CollectIntersectedEdges()
    {
        return CollectIntersectedEdges(_nsdf);
    }

    std::vector<DualContouring::IntersectedEdge> DualContouring::CollectIntersectedEdges(const NarrowBandSDF& field)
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

    bool DualContouring::isSameTriangle(
        const IntersectedEdge& edge, 
        CommonTriangle& common) const
    {
        return isSameTriangle(edge.closest0, edge.closest1, common);
    }

    bool DualContouring::isSameTriangle(
        const ClosestPointResult* closest0,
        const ClosestPointResult* closest1,
        CommonTriangle& common) const
    {
        const auto valid = [&](const ClosestPointResult* closest)
            {
                return closest && closest->faceId >= 0 &&
                    static_cast<std::size_t>(closest->faceId) < _mesh.face.size() &&
                    closest->feature != ClosestFeature::Unknown;
            };


        const auto updateFeature = [&](const ClosestPointResult* closest, int fid, ClosestFeature& feature)
        {
            const CFaceO& source = _mesh.face[closest->faceId];
            const CFaceO& target = _mesh.face[fid];
            feature = ClosestFeature::Unknown;

            switch (closest->feature)
            {
            case ClosestFeature::VertexA:
            case ClosestFeature::VertexB:
            case ClosestFeature::VertexC:
            {
                constexpr int vertexBase = static_cast<int>(ClosestFeature::VertexA);
                const int sourceCorner = static_cast<int>(closest->feature) - vertexBase;
                const auto vertexId = source.V(sourceCorner)->Index();
                for (int i = 0; i < 3; ++i)
                {
                    if (target.V(i)->Index() == vertexId)
                    {
                        feature = static_cast<ClosestFeature>(vertexBase + i);
                        return;
                    }
                }
                break;
            }
            case ClosestFeature::EdgeAB:
            case ClosestFeature::EdgeBC:
            case ClosestFeature::EdgeCA:
            {
                constexpr int edgeBase = static_cast<int>(ClosestFeature::EdgeAB);
                const int sourceEdge = static_cast<int>(closest->feature) - edgeBase;
                const auto sourceId0 = source.V(sourceEdge)->Index();
                const auto sourceId1 = source.V((sourceEdge + 1) % 3)->Index();

                for (int i = 0; i < 3; ++i)
                {
                    const auto targetId0 = target.V(i)->Index();
                    const auto targetId1 = target.V((i + 1) % 3)->Index();
                    if ((targetId0 == sourceId0 && targetId1 == sourceId1) ||
                        (targetId0 == sourceId1 && targetId1 == sourceId0))
                    {
                        feature = static_cast<ClosestFeature>(edgeBase + i);
                        return;
                    }
                }
                break;
            }
            case ClosestFeature::Face:
                feature = ClosestFeature::Face;
                break;
            case ClosestFeature::Unknown:
            default:
                break;
            }
        };

        if (!valid(closest0) || !valid(closest1))
            return false;
        if (closest0->faceId == closest1->faceId)
        {
            common.region0 = closest0->feature;
            common.region1 = closest1->feature;
            common.faceId = closest0->faceId;
            return true;
        }

        std::set<int> feature_pts;
        AppendFeatureVertices(feature_pts, closest0);
        AppendFeatureVertices(feature_pts, closest1);
        if (feature_pts.empty() || feature_pts.size() > 3)
            return false;

        // Every common triangle contains this vertex.
        const CVertexO& vertex = _mesh.vert[*feature_pts.begin()];
        for (vcg::face::VFIterator<CFaceO> it(vertex.cVFp(), vertex.cVFi()); !it.End(); ++it)
        {
            const CFaceO* face = it.F();
            const auto v0 = face->V(0)->Index();
            const auto v1 = face->V(1)->Index();
            const auto v2 = face->V(2)->Index();
            if (std::all_of(feature_pts.begin(), feature_pts.end(), [&](int vertexId)
                { return vertexId == v0 || vertexId == v1 || vertexId == v2; }))
            {
                updateFeature(closest0, face->Index(), common.region0);
                updateFeature(closest1, face->Index(), common.region1);
                common.faceId = face->Index();
                return true;
            }
        }
        return false;
    }

    void DualContouring::AppendFeatureVertices(
        std::set<int>& feature_pts,
        const ClosestPointResult* closest) const
    {
        if (!closest || closest->faceId < 0 || static_cast<std::size_t>(closest->faceId) >= _mesh.face.size())
            return;
        const CFaceO* f = &_mesh.face[closest->faceId];

        switch (closest->feature)
        {
        case ClosestFeature::VertexA:
            feature_pts.insert(f->V(0)->Index());
            break;
        case ClosestFeature::VertexB:
            feature_pts.insert(f->V(1)->Index());
            break;
        case ClosestFeature::VertexC:
            feature_pts.insert(f->V(2)->Index());
            break;
        case ClosestFeature::EdgeAB:
            feature_pts.insert(f->V(0)->Index());
            feature_pts.insert(f->V(1)->Index());
            break;
        case ClosestFeature::EdgeBC:
            feature_pts.insert(f->V(1)->Index());
            feature_pts.insert(f->V(2)->Index());
            break;
        case ClosestFeature::EdgeCA:
            feature_pts.insert(f->V(2)->Index());
            feature_pts.insert(f->V(0)->Index());
            break;
        case ClosestFeature::Face:
            feature_pts.insert(f->V(0)->Index());
            feature_pts.insert(f->V(1)->Index());
            feature_pts.insert(f->V(2)->Index());
            break;
        case ClosestFeature::Unknown:
        default:
            break;
        }
    }

    bool DualContouring::SolveEdgeIntersectionUseAnalyticalSolution(
        const IntersectedEdge& edge, const CommonTriangle& common, Point3m& intersection, ClosestPointResult* closest) const
    {
        Point3i end = edge.start;
        ++end[edge.axis];
        return TrySolveEdgeIntersectionAnalytically(
            _nsdf.GridNodePosition(edge.start), _nsdf.GridNodePosition(end),
            edge.d0, edge.d1, common, intersection, closest);
    }

    bool DualContouring::SolveEdgeIntersectionUseBisectionSearch(
        const IntersectedEdge& edge, Point3m& intersection, ClosestPointResult* closest) const
    {
        if ((edge.d0 < 0) == (edge.d1 < 0))
            return false;

        struct Sample
        {
            Point3m position;
            Scalarm value;
            ClosestPointResult closest;
        };
        const auto makeEndpoint = [&](const Point3i& node, Scalarm value,
                                       const ClosestPointResult* cached)
        {
            Sample sample{_nsdf.GridNodePosition(node), value, {}};
            if (cached)
                sample.closest = *cached;
            else
            {
                Scalarm distance = 0;
                if (!_nsdf.QuerySignedDistance(sample.position, distance, sample.closest))
                    sample.closest.faceId = -1;
            }
            return sample;
        };

        Point3i end = edge.start;
        ++end[edge.axis];
        Sample left = makeEndpoint(edge.start, edge.d0, edge.closest0);
        Sample right = makeEndpoint(end, edge.d1, edge.closest1);
        const auto accept = [&](const Sample& sample)
        {
            intersection = sample.position;
            if (closest)
                *closest = sample.closest;
            return true;
        };
        if (left.value == 0)
            return accept(left);
        if (right.value == 0)
            return accept(right);

        const auto tryAnalytically = [&]()
        {
            CommonTriangle common;
            return isSameTriangle(&left.closest, &right.closest, common) &&
                TrySolveEdgeIntersectionAnalytically(left.position, right.position,
                    left.value, right.value, common, intersection, closest);
        };
        // Cached endpoints were already tried by Build.
        if ((!edge.closest0 || !edge.closest1) && tryAnalytically())
            return true;

        const Scalarm offset = _nsdf.GetOffsetDistance();
        const auto recoverZeroOffset = [&]()
        {
            return offset == 0 && SolveZeroOffsetIntersection(
                edge, left.closest.faceId, right.closest.faceId, intersection, closest);
        };
        for (int iter = 0; iter < 64; ++iter)
        {
            Sample middle{left.position + (right.position - left.position) * Scalarm(0.5), 0, {}};
            if (middle.position == left.position || middle.position == right.position)
            {
                // The stored coordinates cannot represent a point between these endpoints.
                const Sample& best = std::abs(left.value) <= std::abs(right.value) ? left : right;
                if (offset == 0)
                    return (std::abs(best.value) <= kIntersectionTolerance && accept(best)) || recoverZeroOffset();
                if (std::abs(best.value) <= kIntersectionTolerance)
                    return accept(best);
                return RecoverStalledEdgeIntersection(edge, left.position, right.position,
                    best.closest.faceId, intersection, closest);
            }

            Scalarm distance = 0;
            if (!_nsdf.QuerySignedDistance(middle.position, distance, middle.closest))
                return recoverZeroOffset();

            middle.value = distance - offset;
            if (std::abs(middle.value) <= kIntersectionTolerance)
                return accept(middle);

            if ((middle.value < 0) == (left.value < 0))
                left = middle;
            else
                right = middle;

            if (tryAnalytically())
                return true;
        }

        return recoverZeroOffset();
    }

    bool DualContouring::RecoverStalledEdgeIntersection(const IntersectedEdge& edge,
        const Point3m& left, const Point3m& right, int nearestFace,
        Point3m& intersection, ClosestPointResult* closest) const
    {
        Point3i end = edge.start;
        ++end[edge.axis];
        const auto startPosition = _nsdf.GridNodePosition(edge.start);
        const auto endPosition = _nsdf.GridNodePosition(end);
        const auto start = vcg::Point3d::Construct(startPosition);
        const auto finish = vcg::Point3d::Construct(endPosition);
        const double offset = _nsdf.GetOffsetDistance();
        const auto& mesh = _nsdf.GetMesh();

        struct Candidate
        {
            int faceId;
            vcg::Triangle3<double> triangle;
        };
        std::vector<Candidate> candidates;
        double radius = std::numeric_limits<double>::infinity();
        if (nearestFace >= 0 && static_cast<std::size_t>(nearestFace) < mesh.face.size() &&
            !mesh.face[nearestFace].IsD())
        {
            const auto& face = mesh.face[nearestFace];
            const auto a = vcg::Point3d::Construct(face.cP(0));
            const auto b = vcg::Point3d::Construct(face.cP(1));
            const auto c = vcg::Point3d::Construct(face.cP(2));
            if (((b - a) ^ (c - a)).SquaredNorm() > 0)
            {
                // Distance to this triangle is convex along the edge and bounds the nearest distance.
                const vcg::Triangle3<double> triangle(a, b, c);
                vcg::Point3d ignored;
                double startDistance, endDistance;
                vcg::TrianglePointDistance(triangle, start, startDistance, ignored);
                vcg::TrianglePointDistance(triangle, finish, endDistance, ignored);
                radius = std::max(startDistance, endDistance) + kIntersectionTolerance;
            }
        }
        vcg::Box3d bounds;
        bounds.Add(start);
        bounds.Add(finish);
        bounds.Offset(radius);
        for (std::size_t i = 0; i < mesh.face.size(); ++i)
        {
            const auto& face = mesh.face[i];
            if (face.IsD())
                continue;

            bool overlaps = true;
            for (int axis = 0; axis < 3 && overlaps; ++axis)
            {
                const Scalarm a = face.cP(0)[axis];
                const Scalarm b = face.cP(1)[axis];
                const Scalarm c = face.cP(2)[axis];
                overlaps = std::max({a, b, c}) >= bounds.min[axis] &&
                    std::min({a, b, c}) <= bounds.max[axis];
            }
            if (!overlaps)
                continue;

            const auto a = vcg::Point3d::Construct(face.cP(0));
            const auto b = vcg::Point3d::Construct(face.cP(1));
            const auto c = vcg::Point3d::Construct(face.cP(2));
            if (((b - a) ^ (c - a)).SquaredNorm() > 0)
                candidates.push_back({static_cast<int>(i), vcg::Triangle3<double>(a, b, c)});
        }

        struct Sample
        {
            Point3m position;
            double value;
            ClosestPointResult closest;
        };
        const auto query = [&](const Point3m& position, Sample& sample)
        {
            const auto point = vcg::Point3d::Construct(position);
            double distance = std::numeric_limits<double>::infinity();
            const Candidate* nearest = nullptr;
            vcg::Point3d nearestPoint;
            for (const Candidate& candidate : candidates)
            {
                double candidateDistance;
                vcg::Point3d candidatePoint;
                vcg::TrianglePointDistance(candidate.triangle, point, candidateDistance, candidatePoint);
                if (candidateDistance < distance)
                {
                    distance = candidateDistance;
                    nearestPoint = candidatePoint;
                    nearest = &candidate;
                }
            }
            if (!nearest)
                return false;

            const auto& triangle = nearest->triangle;
            const auto ab = triangle.cP(1) - triangle.cP(0);
            const auto ac = triangle.cP(2) - triangle.cP(0);
            const auto normal = ab ^ ac;
            const auto ap = nearestPoint - triangle.cP(0);
            const double areaSquared = normal.SquaredNorm();
            const double weightB = ((ap ^ ac) * normal) / areaSquared;
            const double weightC = ((ab ^ ap) * normal) / areaSquared;
            const double weightA = 1.0 - weightB - weightC;
            constexpr double featureTolerance = 32 * std::numeric_limits<double>::epsilon();
            const unsigned int boundary = (weightA <= featureTolerance ? 1u : 0u) |
                (weightB <= featureTolerance ? 2u : 0u) | (weightC <= featureTolerance ? 4u : 0u);
            constexpr std::array features{ClosestFeature::Face, ClosestFeature::EdgeBC,
                ClosestFeature::EdgeCA, ClosestFeature::VertexC, ClosestFeature::EdgeAB,
                ClosestFeature::VertexB, ClosestFeature::VertexA, ClosestFeature::Unknown};
            sample = {position, distance - offset, {nearest->faceId, Point3m::Construct(nearestPoint),
                static_cast<Scalarm>(distance), static_cast<Scalarm>(distance * distance), features[boundary]}};

            if (distance > 0 && mesh.bbox.IsIn(position))
            {
                Point3m pseudoNormal;
                if (!_nsdf.TryGetClosestPseudoNormal(sample.closest, pseudoNormal))
                    return false;
                if ((point - nearestPoint) * vcg::Point3d::Construct(pseudoNormal) <= 0)
                    sample.value = -distance - offset;
            }
            return true;
        };

        const bool startInside = edge.d0 < 0;
        const auto accept = [&](const Sample& sample)
        {
            intersection = sample.position;
            if (closest)
                *closest = sample.closest;
            return true;
        };
        Sample lo, hi;
        const auto bracketsRoot = [&]
        {
            return (lo.value < 0) == startInside && (hi.value < 0) != startInside;
        };

        // The old interval has no float midpoint. Only its endpoints can be accepted.
        if (query(left, lo) && query(right, hi))
        {
            const Sample& best = std::abs(lo.value) <= std::abs(hi.value) ? lo : hi;
            const double width = static_cast<double>(right[edge.axis]) - left[edge.axis];
            if (best.value == 0 || (bracketsRoot() &&
                (std::abs(best.value) <= kIntersectionTolerance || width <= kIntersectionTolerance)))
                return accept(best);
        }

        if (!query(startPosition, lo) || !query(endPosition, hi))
            return false;
        if (lo.value != 0 && hi.value != 0 && !bracketsRoot())
            return false;

        for (int iteration = 0; iteration < 64; ++iteration)
        {
            const Sample& best = std::abs(lo.value) <= std::abs(hi.value) ? lo : hi;
            const double width = static_cast<double>(hi.position[edge.axis]) - lo.position[edge.axis];
            if (std::abs(best.value) <= kIntersectionTolerance || width <= kIntersectionTolerance)
                return accept(best);

            Point3m midpoint = lo.position;
            midpoint[edge.axis] = static_cast<Scalarm>(lo.position[edge.axis] + width * 0.5);
            if (midpoint == lo.position || midpoint == hi.position)
                return false;

            Sample middle;
            if (!query(midpoint, middle))
                return false;
            if (std::abs(middle.value) <= kIntersectionTolerance)
                return accept(middle);
            if ((middle.value < 0) == startInside)
                lo = middle;
            else
                hi = middle;
        }
        return false;
    }

    bool DualContouring::SolveZeroOffsetIntersection(const IntersectedEdge& edge, int leftFace, int rightFace,
        Point3m& intersection, ClosestPointResult* closest) const
    {
        Point3i endNode = edge.start;
        ++endNode[edge.axis];
        const auto start = _nsdf.GridNodePosition(edge.start);
        const auto end = _nsdf.GridNodePosition(endNode);
        for (int axis = 0; axis < 3; ++axis)
            if (!std::isfinite(start[axis]) || !std::isfinite(end[axis]))
                return false;

        const auto tryFace = [&](std::size_t index)
        {
            const CFaceO& face = _mesh.face[index];
            ClosestFeature feature;
            if (face.IsD() || !detail::IntersectGridEdgeWithTriangle(
                start, end, edge.axis, face, kIntersectionTolerance, intersection, feature))
                return false;

            if (closest)
                *closest = {static_cast<int>(index), intersection, Scalarm(0), Scalarm(0), feature};
            return true;
        };
        for (const int face : {leftFace, rightFace})
            if (face >= 0 && static_cast<std::size_t>(face) < _mesh.face.size() && tryFace(face))
                return true;

        // The closest faces to the last two samples may miss the original grid edge.
        for (std::size_t face = 0; face < _mesh.face.size(); ++face)
            if (face != static_cast<std::size_t>(leftFace) && face != static_cast<std::size_t>(rightFace) && tryFace(face))
                return true;
        return false;
    }

    DualContouring::RegionInfo DualContouring::DescribeRegion(ClosestFeature region)
    {
        switch (region)
        {
        case ClosestFeature::Face:    return {RegionType::Face, -1};
        case ClosestFeature::EdgeAB:  return {RegionType::Edge, 0};
        case ClosestFeature::EdgeBC:  return {RegionType::Edge, 1};
        case ClosestFeature::EdgeCA:  return {RegionType::Edge, 2};
        case ClosestFeature::VertexA: return {RegionType::Vertex, 0};
        case ClosestFeature::VertexB: return {RegionType::Vertex, 1};
        case ClosestFeature::VertexC: return {RegionType::Vertex, 2};
        default:                     return {RegionType::Unknown, -1};
        }
    }

    bool DualContouring::isSameRegion(const CommonTriangle& common)
    {
        return common.region0 != ClosestFeature::Unknown && common.region0 == common.region1;
    }

    bool DualContouring::TrySolveEdgeIntersectionAnalytically(
        const Point3m& start, const Point3m& end, Scalarm f0, Scalarm f1,
        const CommonTriangle& common, Point3m& intersection, ClosestPointResult* closest) const
    {
        if (common.faceId < 0 || static_cast<std::size_t>(common.faceId) >= _mesh.face.size() ||
            common.region0 == ClosestFeature::Unknown || common.region1 == ClosestFeature::Unknown ||
            !HaveOppositeSigns(f0, f1))
            return false;

        const CFaceO& face = _mesh.face[common.faceId];
        const auto first = vcg::Point3d::Construct(start);
        const auto last = vcg::Point3d::Construct(end);
        if (!isSameRegion(common))
            return SolveIntersectionAcrossRegions(first, last, f0, f1, face, common.region0, intersection, closest);

        return SolveIntersectionInRegion(first, last, f0, f1, face, common.region0, intersection, closest);
    }

    bool DualContouring::SolveIntersectionInRegion(
        const vcg::Point3d& start, const vcg::Point3d& end, Scalarm f0, Scalarm f1,
        const CFaceO& face, ClosestFeature region, Point3m& intersection, ClosestPointResult* closest) const
    {
        const auto [type, corner] = DescribeRegion(region);
        if (type == RegionType::Unknown)
            return false;

        const vcg::Point3d segment = end - start;
        const Scalarm offset = _nsdf.GetOffsetDistance();
        const auto verifyRoot = [&](double alpha)
        {
            if (!(alpha >= 0 && alpha <= 1))
                return false;

            const Point3m point = Point3m::Construct(start + segment * alpha);
            Scalarm distance = 0;
            ClosestPointResult hit;
            if (!_nsdf.QuerySignedDistance(point, distance, hit) ||
                std::abs(distance - offset) > kIntersectionTolerance)
                return false;

            intersection = point;
            if (closest)
                *closest = hit;
            return true;
        };

        // Eq. (9): f0 and f1 already include the offset.
        if (type == RegionType::Face)
            return verifyRoot(static_cast<double>(f0) / (static_cast<double>(f0) - f1));

        // Eq. (13): start with the displacement from the vertex.
        const auto featurePoint = vcg::Point3d::Construct(face.P(corner));
        auto delta = start - featurePoint;
        auto step = segment;
        if (type == RegionType::Edge)
        {
            // Eq. (12): keep only the components perpendicular to the edge.
            const auto edge = vcg::Point3d::Construct(face.P((corner + 1) % 3)) - featurePoint;
            const double lengthSquared = edge.SquaredNorm();
            if (lengthSquared == 0)
                return false;
            delta -= edge * ((delta * edge) / lengthSquared);
            step -= edge * ((step * edge) / lengthSquared);
        }

        // Both the cylinder and sphere give |delta + alpha * step|^2 = offset^2.
        const double a = step.SquaredNorm();
        if (a == 0)
            return false;
        const double halfB = delta * step;
        const double c = delta.SquaredNorm() - static_cast<double>(offset) * offset;
        const double discriminant = halfB * halfB - a * c;
        if (discriminant < 0)
            return false;
        if (discriminant == 0)
            return verifyRoot(-halfB / a);

        // Avoid cancellation when one root is close to zero.
        const double q = -halfB - std::copysign(std::sqrt(discriminant), halfB);
        const double root0 = q / a;
        const double root1 = c / q;
        return verifyRoot(std::min(root0, root1)) || verifyRoot(std::max(root0, root1));
    }

    DualContouring::RegionExit DualContouring::FindRegionExit(
        const vcg::Triangle3<double>& triangle, const vcg::Point3d& normal,
        const vcg::Point3d& start, const vcg::Point3d& direction, double leftAlpha, ClosestFeature region)
    {
        constexpr std::array edgeRegions{ClosestFeature::EdgeAB, ClosestFeature::EdgeBC, ClosestFeature::EdgeCA};
        constexpr std::array vertexRegions{ClosestFeature::VertexA, ClosestFeature::VertexB, ClosestFeature::VertexC};

        RegionExit exit;
        const auto edgeDirection = [&](int i) { return triangle.P((i + 1) % 3) - triangle.P(i); };
        const auto considerBoundary = [&](const vcg::Point3d& point, const vcg::Point3d& outward,
                                          ClosestFeature neighbor)
        {
            const double speed = direction * outward;
            if (speed <= 0)
                return;

            // The current region is on the inward side of this plane.
            const double alpha = std::max(leftAlpha, ((point - start) * outward) / speed);
            if (alpha < exit.alpha)
                exit = {alpha, neighbor};
        };

        const auto [type, corner] = DescribeRegion(region);
        switch (type)
        {
        case RegionType::Face:
            // Crossing a side of the triangle enters that edge's region.
            for (int i = 0; i < 3; ++i)
                considerBoundary(triangle.P(i), edgeDirection(i) ^ normal, edgeRegions[i]);
            break;

        case RegionType::Edge:
        {
            const int b = (corner + 1) % 3;
            const auto edge = edgeDirection(corner);
            considerBoundary(triangle.P(corner), -(edge ^ normal), ClosestFeature::Face);
            considerBoundary(triangle.P(corner), -edge, vertexRegions[corner]);
            considerBoundary(triangle.P(b), edge, vertexRegions[b]);
            break;
        }

        case RegionType::Vertex:
        {
            const int previousEdge = (corner + 2) % 3;
            considerBoundary(triangle.P(corner), edgeDirection(corner), edgeRegions[corner]);
            considerBoundary(triangle.P(corner), -edgeDirection(previousEdge), edgeRegions[previousEdge]);
            break;
        }

        default:
            break;
        }

        return exit;
    }

    bool DualContouring::SolveIntersectionAcrossRegions(
        const vcg::Point3d& start, const vcg::Point3d& end, Scalarm f0, Scalarm f1,
        const CFaceO& face, ClosestFeature startRegion, Point3m& intersection, ClosestPointResult* closest) const
    {
        const auto origin = vcg::Point3d::Construct(face.P(0));
        const vcg::Triangle3<double> triangle(vcg::Point3d(0, 0, 0),
            vcg::Point3d::Construct(face.P(1)) - origin, vcg::Point3d::Construct(face.P(2)) - origin);
        const vcg::Point3d normal = triangle.P(1) ^ triangle.P(2);
        if (normal.SquaredNorm() == 0)
            return false;

        const vcg::Point3d localStart = start - origin;
        const vcg::Point3d direction = end - start;
        const Scalarm offset = _nsdf.GetOffsetDistance();
        ClosestFeature region = startRegion;
        double leftAlpha = 0.0;
        Scalarm leftValue = f0;

        // A straight line can visit each of the seven convex regions at most once.
        constexpr int regionCount = 7;
        for (int i = 0; i < regionCount && region != ClosestFeature::Unknown; ++i)
        {
            const RegionExit exit = FindRegionExit(triangle, normal, localStart, direction, leftAlpha, region);
            if (exit.alpha == leftAlpha)
            {
                // Two boundaries can meet at the same point on the grid edge.
                region = exit.nextRegion;
                continue;
            }

            const bool atEnd = exit.nextRegion == ClosestFeature::Unknown;
            const auto right = atEnd ? end : start + direction * exit.alpha;
            Scalarm rightValue = f1;
            Point3m cutPoint;
            ClosestPointResult hit;
            if (!atEnd)
            {
                cutPoint = Point3m::Construct(right);
                if (!_nsdf.QuerySignedDistance(cutPoint, rightValue, hit))
                    return false;
                rightValue -= offset;
            }

            if (HaveOppositeSigns(leftValue, rightValue))
            {
                const auto left = start + direction * leftAlpha;
                return SolveIntersectionInRegion(left, right, leftValue, rightValue, face, region, intersection, closest);
            }
            if (!atEnd && std::abs(rightValue) <= kIntersectionTolerance)
            {
                intersection = cutPoint;
                if (closest)
                    *closest = hit;
                return true;
            }

            leftAlpha = exit.alpha;
            leftValue = rightValue;
            region = exit.nextRegion;
        }

        return false;
    }

    bool DualContouring::HaveOppositeSigns(Scalarm a, Scalarm b)
    {
        return (a < 0 && b > 0) || (a > 0 && b < 0);
    }
}
