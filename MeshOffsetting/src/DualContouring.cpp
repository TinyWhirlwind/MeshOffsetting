#include "DualContouring.h"
#include "CMeshO.h"

#include <vcg/space/distance3.h>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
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
                    const auto corners = FaceCorners(face / 2, face % 2);
                    for (int i = 0; i < 4; ++i)
                        faceMasks[face] |= 1u << LocalEdge(corners[i], corners[(i + 1) % 4]);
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
            int vertex = kNoVertex;
            int tetraCell = kNoVertex;
        };

        struct TetraCell
        {
            std::array<int, 12> edgeVertices;
            TetraCell() { edgeVertices.fill(kNoVertex); }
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

        struct DiagonalVertices
        {
            std::array<int, 3> ids{kNoVertex, kNoVertex, kNoVertex};
        };

        using ContourTriangle = std::array<int, 3>;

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

        template <typename VertexOnEdge, typename AppendTriangle>
        void ContourTetrahedron(const std::array<int, 4>& nodes, const std::array<double, 9>& values,
            const std::array<Point3m, 9>& points, const std::vector<Point3m>& positions,
            VertexOnEdge&& vertexOnEdge, AppendTriangle&& appendTriangle)
        {
            std::array<int, 4> inside{}, outside{};
            int ni = 0, no = 0;
            for (const int node : nodes)
            {
                if (values[node] < 0)
                    inside[ni++] = node;
                else
                    outside[no++] = node;
            }
            if (ni == 0 || no == 0)
                return;

            std::array<int, 4> vertices;
            const bool quad = ni == 2;
            if (quad)
            {
                vertices = {vertexOnEdge(inside[0], outside[0]), vertexOnEdge(inside[0], outside[1]),
                    vertexOnEdge(inside[1], outside[1]), vertexOnEdge(inside[1], outside[0])};
            }
            else
            {
                const auto& one = ni == 1 ? inside : outside;
                const auto& three = ni == 1 ? outside : inside;
                for (int i = 0; i < 3; ++i)
                    vertices[i] = vertexOnEdge(one[0], three[i]);
            }
            const auto a = vcg::Point3d::Construct(positions[vertices[0]]);
            const auto b = vcg::Point3d::Construct(positions[vertices[1]]);
            const auto c = vcg::Point3d::Construct(positions[vertices[2]]);
            const auto interior = vcg::Point3d::Construct(points[inside[0]]);
            const bool reverse = ((b - a) ^ (c - a)) * (interior - a) > 0;
            const auto emit = [&](int i, int j)
            {
                if (reverse)
                    std::swap(i, j);
                appendTriangle(ContourTriangle{vertices[0], vertices[i], vertices[j]});
            };
            emit(1, 2);
            if (quad)
                emit(2, 3);
        }

        void ContourAmbiguousCell(const NarrowBandSDF& field, const ContourCell& cell,
            const TetraCell& tetraCell, const std::vector<ContourCell>& cells,
            const std::unordered_map<Point3i, int, GridCoordHash>& cellIds,
            std::unordered_map<Point3i, DiagonalVertices, GridCoordHash>& faceVertices,
            std::vector<Point3m>& positions, std::vector<ContourTriangle>& triangles)
        {
            // Cone the triangulated cell boundary to its center. The resulting
            // tetrahedra keep separate surface patches from sharing one QEF vertex.
            constexpr int center = 8;
            std::array<Point3m, 9> points;
            std::array<double, 9> values{};
            for (int i = 0; i < center; ++i)
            {
                const Point3i node = cell.node + CornerOffset(i);
                Scalarm distance;
                if (!field.EvaluateNodeDistance(node, distance))
                    throw std::runtime_error("DualContouring could not sample an ambiguous cell");
                points[i] = field.GridNodePosition(node);
                values[i] = static_cast<double>(distance) - field.GetOffsetDistance();
                values[center] += values[i] / 8;
            }
            points[center] = Point3m::Construct((vcg::Point3d::Construct(points[0]) +
                                                vcg::Point3d::Construct(points[7])) * 0.5);
            std::array<int, 8> radialVertices;
            radialVertices.fill(kNoVertex);
            const auto interpolate = [&](int a, int b)
            {
                // Keep crossings away from tetrahedron corners, including exact-zero samples.
                const double t = std::clamp(values[a] / (values[a] - values[b]),
                    kInteriorFraction, 1 - kInteriorFraction);
                const auto p = vcg::Point3d::Construct(points[a]);
                const auto q = vcg::Point3d::Construct(points[b]);
                return AppendContourVertex(positions, Point3m::Construct(p + (q - p) * t));
            };

            for (int face = 0; face < 6; ++face)
            {
                const int axis = face / 2;
                const int side = face % 2;
                auto corners = FaceCorners(axis, side);
                const bool same02 = (values[corners[0]] < 0) == (values[corners[2]] < 0);
                const bool same13 = (values[corners[1]] < 0) == (values[corners[3]] < 0);
                // Both incident cells choose the same diagonal in grid coordinates.
                const double determinant = values[corners[0]] * values[corners[2]] -
                                           values[corners[1]] * values[corners[3]];
                if ((!same02 && same13) || (same02 && same13 && determinant < 0))
                    std::rotate(corners.begin(), corners.begin() + 1, corners.end());

                Point3i faceNode = cell.node, neighborNode = cell.node;
                faceNode[axis] += side;
                neighborNode[axis] += side == 0 ? -1 : 1;
                const auto neighbor = cellIds.find(neighborNode);
                const int neighborVertex = neighbor == cellIds.end() ? kNoVertex : cells[neighbor->second].vertex;
                const auto vertexOnEdge = [&](int a, int b)
                {
                    if (a == center || b == center)
                    {
                        const int corner = a == center ? b : a;
                        int& id = radialVertices[corner];
                        if (id == kNoVertex)
                            id = interpolate(corner, center);
                        return id;
                    }
                    if (std::has_single_bit(static_cast<unsigned int>(a ^ b)))
                    {
                        const int id = tetraCell.edgeVertices[LocalEdge(a, b)];
                        if (id == kNoVertex)
                            throw std::runtime_error("DualContouring found inconsistent grid edge samples");
                        return id;
                    }
                    int& id = faceVertices[faceNode].ids[axis];
                    if (id == kNoVertex)
                        id = interpolate(corners[0], corners[2]);
                    return id;
                };

                for (int i = 1; i < 3; ++i)
                {
                    const std::array<int, 4> nodes{corners[0], corners[i], corners[i + 1], center};
                    std::array<int, 2> faceArc{};
                    int arcSize = 0;
                    if (neighborVertex != kNoVertex)
                    {
                        for (int j = 0; j < 3; ++j)
                        {
                            const int a = nodes[j], b = nodes[(j + 1) % 3];
                            if ((values[a] < 0) != (values[b] < 0))
                                faceArc[arcSize++] = vertexOnEdge(a, b);
                        }
                    }
                    const auto appendTriangle = [&](const ContourTriangle& triangle)
                    {
                        triangles.push_back(triangle);
                        // Connect the regular cell to the same face arc, with opposite winding.
                        if (arcSize == 2)
                        {
                            for (int j = 0; j < 3; ++j)
                            {
                                const int a = triangle[j], b = triangle[(j + 1) % 3];
                                if ((a == faceArc[0] && b == faceArc[1]) || (a == faceArc[1] && b == faceArc[0]))
                                    triangles.push_back({b, a, neighborVertex});
                            }
                        }
                    };
                    ContourTetrahedron(nodes, values, points, positions, vertexOnEdge, appendTriangle);
                }
            }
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

        void Add(const EdgeIntersection& sample)
        {
            const Eigen::Vector3d point(static_cast<double>(sample.position.X()) - minimum.X(),
                static_cast<double>(sample.position.Y()) - minimum.Y(),
                static_cast<double>(sample.position.Z()) - minimum.Z());
            const Eigen::Vector3d normal(sample.normal.X(), sample.normal.Y(), sample.normal.Z());
            normalMatrix.noalias() += normal * normal.transpose();
            rhs += normal * normal.dot(point);
            pointSum += point;
            ++sampleCount;
        }

        bool Solve(Point3m& vertex) const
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
            if (!solveActiveSet(0, best))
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
        std::vector<EdgeIntersection> intersections;
        intersections.reserve(edges.size());
        const Scalarm offset = _nsdf.GetOffsetDistance();
        for (const auto& edge : edges)
        {
            CommonTriangle common;
            Point3m point;
            ClosestPointResult closest;
            const bool solvedAnalytically = isSameTriangle(edge, common) &&
                SolveEdgeIntersectionUseAnalyticalSolution(edge, common, point, &closest);
            if (!solvedAnalytically && !SolveEdgeIntersectionUseBisectionSearch(edge, point, &closest))
                continue;
            if (closest.faceId < 0)
                continue;

            vcg::Point3d normal = vcg::Point3d::Construct(point) -
                vcg::Point3d::Construct(closest.closest_point);
            if (offset < 0)
                normal = -normal;
            double length = normal.Norm();
            if (offset == 0 || !(length > 0) || !std::isfinite(length))
            {
                Point3m pseudoNormal;
                if (!_nsdf.TryGetClosestPseudoNormal(closest, pseudoNormal))
                    continue;
                normal = vcg::Point3d::Construct(pseudoNormal);
                length = normal.Norm();
            }
            if (length > 0 && std::isfinite(length))
                intersections.push_back({edge.start, edge.axis, point,
                    Point3m::Construct(normal / length), edge.d0 < 0});
        }
        _failedIntersections = edges.size() - intersections.size();
        _intersections.swap(intersections);
    }

    const std::vector<DualContouring::EdgeIntersection>& DualContouring::GetIntersections() const
    {
        return _intersections;
    }

    void DualContouring::Reconstruct(CMeshO& output) const
    {
        if (_failedIntersections != 0)
            throw std::runtime_error("DualContouring could not resolve " +
                std::to_string(_failedIntersections) + " grid edge intersections");
        const std::size_t maxMeshCount = std::numeric_limits<int>::max();
        if (_intersections.size() > maxMeshCount / 2)
            throw std::length_error("DualContouring exceeds the mesh face limit");

        using CellRing = std::array<int, 4>;
        std::vector<CellRing> rings;
        rings.reserve(_intersections.size());
        std::vector<Point3m> positions;
        std::vector<ContourCell> cells;
        cells.reserve(_intersections.size());
        std::unordered_map<Point3i, int, GridCoordHash> cellIds;
        cellIds.reserve(_intersections.size());
        std::vector<TetraCell> tetraCells;

        // Build one ring of four cells per edge and accumulate the QEFs.
        {
            std::vector<CellQef> qefs;
            qefs.reserve(_intersections.size());
            const Point3i cellCount = _nsdf.GetGridSize() - Point3i(1, 1, 1);
            for (const EdgeIntersection& sample : _intersections)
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
                        qefs.push_back({_nsdf.GridNodePosition(node),
                            _nsdf.GridNodePosition(node + Point3i(1, 1, 1))});
                    }
                    const int cellId = insertion.first->second;
                    ring[i] = cellId;
                    cells[cellId].edgeMask |= 1u << CellEdgeIndex(sample, node);
                    qefs[cellId].Add(sample);
                }
                rings.push_back(ring);
            }

            // Regular cells get one QEF vertex. Ambiguous cells are contoured later.
            const auto& contourTypes = CellContours();
            int vertexCount = 0;
            for (ContourCell& cell : cells)
            {
                switch (contourTypes[cell.edgeMask])
                {
                case CellContour::SingleLoop:
                    cell.vertex = vertexCount++;
                    break;
                case CellContour::Ambiguous:
                    cell.tetraCell = static_cast<int>(tetraCells.size());
                    tetraCells.emplace_back();
                    break;
                case CellContour::Incomplete:
                    throw std::runtime_error("DualContouring found incomplete contours on a grid face");
                }
            }
            positions.resize(vertexCount);
            const int count = static_cast<int>(cells.size());
            int failedCells = 0;
#pragma omp parallel for if(count >= 256) reduction(+:failedCells) schedule(static)
            for (int i = 0; i < count; ++i)
            {
                const int vertex = cells[i].vertex;
                if (vertex != kNoVertex && !qefs[i].Solve(positions[vertex]))
                    ++failedCells;
            }

            if (failedCells != 0)
                throw std::runtime_error("DualContouring could not place a vertex inside a cell");

        }

        if (tetraCells.empty())
            cellIds.clear();

        // First connect the regular cells around each grid edge.
        std::vector<ContourTriangle> triangles;
        triangles.reserve(2 * _intersections.size());
        for (std::size_t i = 0; i < _intersections.size(); ++i)
        {
            const EdgeIntersection& sample = _intersections[i];
            const CellRing& cellRing = rings[i];
            CellRing cellVertices;
            bool hasAmbiguousCell = false;
            for (int j = 0; j < 4; ++j)
            {
                cellVertices[j] = cells[cellRing[j]].vertex;
                if (cellVertices[j] == kNoVertex)
                    hasAmbiguousCell = true;
            }

            Point3i endNode = sample.start;
            ++endNode[sample.axis];
            const Point3m startPoint = _nsdf.GridNodePosition(sample.start);
            const Point3m endPoint = _nsdf.GridNodePosition(endNode);

            if (hasAmbiguousCell)
            {
                // Keep each face arc separate at the boundary of an ambiguous cell.
                const Point3m edgePoint = InteriorEdgePoint(sample, startPoint, endPoint);
                const int edgeVertex = AppendContourVertex(positions, edgePoint);
                for (int j = 0; j < 4; ++j)
                {
                    const ContourCell& cell = cells[cellRing[j]];
                    const int next = (j + 1) % 4;
                    if (cell.tetraCell != kNoVertex)
                    {
                        const int edge = CellEdgeIndex(sample, cell.node);
                        tetraCells[cell.tetraCell].edgeVertices[edge] = edgeVertex;
                    }
                    else if (cellVertices[next] != kNoVertex)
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

            const int diagonalStart = diagonal02 ? 0 : diagonal13 ? 1 : kNoVertex;

            if (diagonalStart != kNoVertex)
            {
                const int a = cellVertices[diagonalStart];
                const int b = cellVertices[(diagonalStart + 1) % 4];
                const int c = cellVertices[(diagonalStart + 2) % 4];
                const int d = cellVertices[(diagonalStart + 3) % 4];
                AppendEdgeTriangle(triangles, sample.startInside, a, b, c);
                AppendEdgeTriangle(triangles, sample.startInside, a, c, d);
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

        // Complete the ambiguous cells using the edge vertices shared with their neighbors.
        std::unordered_map<Point3i, DiagonalVertices, GridCoordHash> faceVertices;
        for (const ContourCell& cell : cells)
        {
            if (cell.tetraCell != kNoVertex)
                ContourAmbiguousCell(_nsdf, cell, tetraCells[cell.tetraCell], cells, cellIds,
                    faceVertices, positions, triangles);
        }

        if (positions.size() > maxMeshCount || triangles.size() > maxMeshCount)
            throw std::length_error("DualContouring exceeds the mesh size limit");

        CMeshO mesh;
        vcg::tri::Allocator<CMeshO>::AddVertices(mesh, positions.size());
        for (std::size_t i = 0; i < positions.size(); ++i)
            mesh.vert[i].P() = positions[i];
        vcg::tri::Allocator<CMeshO>::AddFaces(mesh, triangles.size());
        for (std::size_t i = 0; i < triangles.size(); ++i)
        {
            CFaceO& face = mesh.face[i];
            const ContourTriangle& triangle = triangles[i];
            for (int j = 0; j < 3; ++j)
                face.V(j) = &mesh.vert[triangle[j]];
        }
        mesh.updateBoxAndNormals();
        swap(output, mesh);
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
        std::vector<IntersectedEdge> edges;
        const Scalarm offset = _nsdf.GetOffsetDistance();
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
                if (!_nsdf.TryGetNodeDistance(end, endDistance))
                {
                    continue;
                }

                const Scalarm d1 = endDistance - offset;
                // Classify nodes exactly on the surface consistently as outside.
                if ((d0 < 0) != (d1 < 0))
                {
                    const auto* closest1 = closest0 ? _nsdf.FindStoredClosestPoint(end) : nullptr;
                    edges.push_back({start, axis, d0, d1, closest0, closest1});
                }
            }
        };

        const bool usedClosestPoints = _nsdf.ForEachStoredNodeWithClosestPoint(
            [&](const Point3i& start, const GridNode& node, const ClosestPointResult& closest)
            {
                collectFromNode(start, node.signed_distance, &closest);
            });
        if (!usedClosestPoints)
        {
            _nsdf.ForEachStoredNodeDistance([&](const Point3i& start, Scalarm distance)
            {
                collectFromNode(start, distance, nullptr);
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

        const Scalarm offset = _nsdf.GetOffsetDistance();
        for (int iter = 0; iter < 64; ++iter)
        {
            Sample middle{left.position + (right.position - left.position) * Scalarm(0.5), 0, {}};
            if (middle.position == left.position || middle.position == right.position)
            {
                // The stored coordinates cannot represent a point between these endpoints.
                const Sample& best = std::abs(left.value) <= std::abs(right.value) ? left : right;
                const Scalarm step = right.position[edge.axis] - left.position[edge.axis];
                return std::abs(best.value) <= kIntersectionTolerance + step && accept(best);
            }

            Scalarm distance = 0;
            if (!_nsdf.QuerySignedDistance(middle.position, distance, middle.closest))
                return false;

            middle.value = distance - offset;
            if (std::abs(middle.value) <= kIntersectionTolerance)
                return accept(middle);

            if ((middle.value < 0) == (left.value < 0))
                left = middle;
            else
                right = middle;

            CommonTriangle common;
            if (isSameTriangle(&left.closest, &right.closest, common) &&
                TrySolveEdgeIntersectionAnalytically(left.position, right.position,
                    left.value, right.value, common, intersection, closest))
            {
                return true;
            }
        }

        return false;
    }

    bool DualContouring::TrySolveEdgeIntersectionAnalytically(
        const Point3m& start, const Point3m& end, Scalarm f0, Scalarm f1,
        const CommonTriangle& common, Point3m& intersection, ClosestPointResult* closest) const
    {
        if (common.faceId < 0 || static_cast<std::size_t>(common.faceId) >= _mesh.face.size() ||
            common.region0 == ClosestFeature::Unknown || common.region1 == ClosestFeature::Unknown ||
            !HaveOppositeSigns(f0, f1))
            return false;

        const Scalarm offset = _nsdf.GetOffsetDistance();
        const auto verifyRoot = [&](const vcg::Point3d& worldStart, const vcg::Point3d& step, double t)
        {
            if (!(t >= 0 && t <= 1))
                return false;
            const Point3m point = Point3m::Construct(worldStart + step * t);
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
        const auto faceRoot = [](Scalarm fa, Scalarm fb)
        {
            return static_cast<double>(fa) / (static_cast<double>(fa) - fb);
        };
        if (common.region0 == ClosestFeature::Face && common.region1 == ClosestFeature::Face)
        {
            const vcg::Point3d worldStart = vcg::Point3d::Construct(start);
            return verifyRoot(worldStart, vcg::Point3d::Construct(end) - worldStart, faceRoot(f0, f1));
        }

        const CFaceO& face = _mesh.face[common.faceId];
        const vcg::Point3d origin = vcg::Point3d::Construct(face.P(0));
        const vcg::Triangle3<double> triangle(vcg::Point3d(0, 0, 0),
            vcg::Point3d::Construct(face.P(1)) - origin, vcg::Point3d::Construct(face.P(2)) - origin);
        const vcg::Point3d normal = triangle.P(1) ^ triangle.P(2);
        if (normal.SquaredNorm() == 0)
            return false;

        const vcg::Point3d first = vcg::Point3d::Construct(start) - origin;
        const vcg::Point3d last = vcg::Point3d::Construct(end) - origin;
        const double radiusSquared = static_cast<double>(offset) * offset;

        const auto solveRegion = [&](const vcg::Point3d& a, const vcg::Point3d& b,
                                     Scalarm fa, Scalarm fb, ClosestFeature feature)
        {
            const vcg::Point3d worldStart = origin + a;
            const vcg::Point3d segment = b - a;
            if (feature == ClosestFeature::Face)
                return verifyRoot(worldStart, segment, faceRoot(fa, fb));

            int vertex;
            switch (feature)
            {
            case ClosestFeature::EdgeAB:
            case ClosestFeature::VertexA: vertex = 0; break;
            case ClosestFeature::EdgeBC:
            case ClosestFeature::VertexB: vertex = 1; break;
            case ClosestFeature::EdgeCA:
            case ClosestFeature::VertexC: vertex = 2; break;
            default: return false;
            }

            vcg::Point3d delta = a - triangle.P(vertex);
            vcg::Point3d step = segment;
            if (feature == ClosestFeature::EdgeAB || feature == ClosestFeature::EdgeBC ||
                feature == ClosestFeature::EdgeCA)
            {
                const vcg::Point3d edge = triangle.P((vertex + 1) % 3) - triangle.P(vertex);
                const double inverseLengthSquared = 1.0 / edge.SquaredNorm();
                delta -= edge * ((delta * edge) * inverseLengthSquared);
                step -= edge * ((step * edge) * inverseLengthSquared);
            }

            // The line meets the cylinder or sphere where |delta + t * step|^2 = r^2.
            const double quadratic = step.SquaredNorm();
            if (quadratic == 0)
                return false;
            const double halfLinear = delta * step;
            const double constant = delta.SquaredNorm() - radiusSquared;
            const double discriminant = halfLinear * halfLinear - quadratic * constant;
            if (discriminant < 0)
                return false;
            if (discriminant == 0)
                return verifyRoot(worldStart, segment, -halfLinear / quadratic);

            const double q = -halfLinear - std::copysign(std::sqrt(discriminant), halfLinear);
            const double root0 = q / quadratic;
            const double root1 = constant / q;
            return verifyRoot(worldStart, segment, std::min(root0, root1)) ||
                verifyRoot(worldStart, segment, std::max(root0, root1));
        };

        if (common.region0 == common.region1)
            return solveRegion(first, last, f0, f1, common.region0);

        // Each triangle edge gives a face-edge plane and two edge-vertex planes.
        const vcg::Point3d direction = last - first;
        std::array<double, 9> cuts;
        std::size_t cutCount = 0;
        const auto addCut = [&](const vcg::Point3d& point, const vcg::Point3d& planeNormal)
        {
            const double denominator = direction * planeNormal;
            if (denominator == 0)
                return;
            const double t = ((point - first) * planeNormal) / denominator;
            if (t > 0 && t < 1)
                cuts[cutCount++] = t;
        };
        for (int i = 0; i < 3; ++i)
        {
            const vcg::Point3d& a = triangle.P(i);
            const vcg::Point3d& b = triangle.P((i + 1) % 3);
            const vcg::Point3d edge = b - a;
            addCut(a, edge ^ normal);
            addCut(a, edge);
            addCut(b, edge);
        }

        const auto cutsEnd = cuts.begin() + cutCount;
        std::sort(cuts.begin(), cutsEnd);
        const auto uniqueEnd = std::unique(cuts.begin(), cutsEnd);
        vcg::Point3d left = first;
        Scalarm leftValue = f0;
        for (auto cut = cuts.begin(); cut != uniqueEnd; ++cut)
        {
            const vcg::Point3d right = first + direction * *cut;
            const Point3m point = Point3m::Construct(origin + right);
            Scalarm distance = 0;
            ClosestPointResult hit;
            if (!_nsdf.QuerySignedDistance(point, distance, hit))
                return false;
            const Scalarm rightValue = distance - offset;

            if (HaveOppositeSigns(leftValue, rightValue))
            {
                const ClosestFeature region = ClassifyTriangleRegion(triangle, normal, (left + right) * 0.5);
                return solveRegion(left, right, leftValue, rightValue, region);
            }
            if (std::abs(rightValue) <= kIntersectionTolerance)
            {
                if (closest)
                    *closest = hit;
                intersection = point;
                return true;
            }
            left = right;
            leftValue = rightValue;
        }

        // The endpoint was already sampled by the caller and closes the remaining bracket.
        const ClosestFeature region = ClassifyTriangleRegion(triangle, normal, (left + last) * 0.5);
        return solveRegion(left, last, leftValue, f1, region);
    }

    bool DualContouring::HaveOppositeSigns(Scalarm a, Scalarm b)
    {
        return (a < 0 && b > 0) || (a > 0 && b < 0);
    }

    ClosestFeature DualContouring::ClassifyTriangleRegion(const vcg::Triangle3<double>& triangle,
        const vcg::Point3d& normal,
        const vcg::Point3d& point)
    {
        vcg::Point3d closest;
        double distance = 0;
        vcg::TrianglePointDistance(triangle, point, distance, closest);

        vcg::Point3d weights;
        if (!vcg::InterpolationParameters(triangle, normal, closest, weights))
            return ClosestFeature::Unknown;

        constexpr double tolerance = 64 * std::numeric_limits<double>::epsilon();
        const bool aIsZero = std::abs(weights.X()) <= tolerance;
        const bool bIsZero = std::abs(weights.Y()) <= tolerance;
        const bool cIsZero = std::abs(weights.Z()) <= tolerance;
        if (bIsZero && cIsZero) return ClosestFeature::VertexA;
        if (aIsZero && cIsZero) return ClosestFeature::VertexB;
        if (aIsZero && bIsZero) return ClosestFeature::VertexC;
        if (cIsZero) return ClosestFeature::EdgeAB;
        if (aIsZero) return ClosestFeature::EdgeBC;
        if (bIsZero) return ClosestFeature::EdgeCA;
        return ClosestFeature::Face;
    }
}
