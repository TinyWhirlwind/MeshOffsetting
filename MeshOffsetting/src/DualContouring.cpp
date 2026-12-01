#include "DualContouring.h"
#include "CMeshO.h"
#include "Tolerance.h"

#include <vcg/space/distance3.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace meshoffsetting
{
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
        for (const auto& edge : edges)
        {
            int faceId = -1;
            Point3m point;
            const bool solvedAnalytically = isSameTriangle(edge, faceId) &&
                SolveEdgeIntersectionUseAnalyticalSolution(edge, faceId, point);
            if (solvedAnalytically || SolveEdgeIntersectionUseBisectionSearch(edge, point))
            {
                intersections.push_back({edge.start, edge.axis, point});
            }
        }
        _intersections.swap(intersections);
    }

    const std::vector<DualContouring::EdgeIntersection>& DualContouring::GetIntersections() const
    {
        return _intersections;
    }

    std::vector<DualContouring::IntersectedEdge> DualContouring::CollectIntersectedEdges()
    {
        std::vector<IntersectedEdge> edges;
        const Scalarm offset = _nsdf.GetOffsetDistance();
        const auto collectFromNode = [&](const Point3i& start, Scalarm distance,
                                       const ClosestPointResult* closest0)
        {
            const Scalarm d0 = distance - offset;
            if (d0 == 0)
            {
                return;
            }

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
                if (HaveOppositeSigns(d0, d1))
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

    bool DualContouring::isSameTriangle(const IntersectedEdge& edge, int& faceId) const
    {
        return isSameTriangle(edge.closest0, edge.closest1, faceId);
    }

    bool DualContouring::isSameTriangle(const ClosestPointResult* closest0, const ClosestPointResult* closest1,
                                        int& faceId) const
    {
        faceId = -1;
        const auto valid = [&](const ClosestPointResult* closest)
            {
                return closest && closest->faceId >= 0 &&
                    static_cast<std::size_t>(closest->faceId) < _mesh.face.size() &&
                    closest->feature != ClosestFeature::Unknown;
            };

        if (!valid(closest0) || !valid(closest1))
            return false;

        if (closest0->faceId == closest1->faceId)
        {
            faceId = closest0->faceId;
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
                faceId = face->Index();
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
        const IntersectedEdge& edge, int faceId, Point3m& intersection) const
    {
        Point3i end = edge.start;
        ++end[edge.axis];
        return TrySolveEdgeIntersectionAnalytically(
            _nsdf.GridNodePosition(edge.start), _nsdf.GridNodePosition(end),
            edge.d0, edge.d1, faceId, intersection);
    }

    bool DualContouring::SolveEdgeIntersectionUseBisectionSearch(
        const IntersectedEdge& edge, Point3m& intersection) const
    {
        if (!HaveOppositeSigns(edge.d0, edge.d1))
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

        const Scalarm offset = _nsdf.GetOffsetDistance();
        for (int iter = 0; iter < 64; ++iter)
        {
            Sample middle{left.position + (right.position - left.position) * Scalarm(0.5), 0, {}};
            if (middle.position == left.position || middle.position == right.position)
                break;

            Scalarm distance = 0;
            if (!_nsdf.QuerySignedDistance(middle.position, distance, middle.closest))
                return false;

            middle.value = distance - offset;
            if (std::abs(middle.value) <= epsilon)
            {
                intersection = middle.position;
                return true;
            }

            if ((middle.value < 0) == (left.value < 0))
                left = middle;
            else
                right = middle;

            int faceId = -1;
            if (isSameTriangle(&left.closest, &right.closest, faceId) &&
                TrySolveEdgeIntersectionAnalytically(left.position, right.position,
                    left.value, right.value, faceId, intersection))
            {
                return true;
            }
        }

        return false;
    }

    bool DualContouring::TrySolveEdgeIntersectionAnalytically(
        const Point3m& start, const Point3m& end, Scalarm f0, Scalarm f1,
        int faceId, Point3m& intersection) const
    {
        if (faceId < 0 || static_cast<std::size_t>(faceId) >= _mesh.face.size() || !HaveOppositeSigns(f0, f1))
            return false;

        const CFaceO& face = _mesh.face[faceId];
        const vcg::Point3d origin = vcg::Point3d::Construct(face.P(0));
        const vcg::Triangle3<double> triangle(vcg::Point3d(0, 0, 0),
            vcg::Point3d::Construct(face.P(1)) - origin, vcg::Point3d::Construct(face.P(2)) - origin);
        const vcg::Point3d normal = triangle.P(1) ^ triangle.P(2);
        if (normal.SquaredNorm() == 0)
            return false;

        const vcg::Point3d first = vcg::Point3d::Construct(start) - origin;
        const vcg::Point3d last = vcg::Point3d::Construct(end) - origin;
        const vcg::Point3d direction = last - first;
        const Scalarm offset = _nsdf.GetOffsetDistance();
        const double radiusSquared = static_cast<double>(offset) * offset;

        const auto solveRegion = [&](const vcg::Point3d& a, const vcg::Point3d& b,
                                     Scalarm fa, Scalarm fb, ClosestFeature feature)
        {
            const auto verifyRoot = [&](double t)
            {
                if (!(t >= 0 && t <= 1))
                    return false;
                const Point3m point = Point3m::Construct(origin + a + (b - a) * t);
                Scalarm distance = 0;
                if (!_nsdf.QuerySignedDistance(point, distance) || std::abs(distance - offset) > epsilon)
                    return false;
                intersection = point;
                return true;
            };

            if (feature == ClosestFeature::Face)
                return verifyRoot(static_cast<double>(fa) / (static_cast<double>(fa) - fb));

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
            vcg::Point3d step = b - a;
            if (feature == ClosestFeature::EdgeAB || feature == ClosestFeature::EdgeBC ||
                feature == ClosestFeature::EdgeCA)
            {
                const vcg::Point3d edge = triangle.P((vertex + 1) % 3) - triangle.P(vertex);
                const vcg::Point3d axis = edge / edge.Norm();
                delta -= axis * (delta * axis);
                step -= axis * (step * axis);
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
                return verifyRoot(-halfLinear / quadratic);

            const double q = -halfLinear - std::copysign(std::sqrt(discriminant), halfLinear);
            const double root0 = q / quadratic;
            const double root1 = constant / q;
            return verifyRoot(std::min(root0, root1)) || verifyRoot(std::max(root0, root1));
        };

        const ClosestFeature firstRegion = ClassifyTriangleRegion(triangle, normal, first);
        const ClosestFeature lastRegion = ClassifyTriangleRegion(triangle, normal, last);
        if (firstRegion == ClosestFeature::Unknown || lastRegion == ClosestFeature::Unknown)
            return false;
        if (firstRegion == lastRegion)
            return solveRegion(first, last, f0, f1, firstRegion);

        // Each triangle edge gives a face-edge plane and two edge-vertex planes.
        std::array<double, 11> cuts{0, 1};
        std::size_t cutCount = 2;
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
        for (auto cut = cuts.begin() + 1; cut != uniqueEnd; ++cut)
        {
            const bool atEnd = *cut == 1;
            const vcg::Point3d right = atEnd ? last : first + direction * *cut;
            const Point3m point = atEnd ? end : Point3m::Construct(origin + right);
            Scalarm rightValue = f1;
            if (!atEnd)
            {
                Scalarm distance = 0;
                if (!_nsdf.QuerySignedDistance(point, distance))
                    return false;
                rightValue = distance - offset;
            }

            if (HaveOppositeSigns(leftValue, rightValue))
            {
                const ClosestFeature region = ClassifyTriangleRegion(triangle, normal, (left + right) * 0.5);
                return solveRegion(left, right, leftValue, rightValue, region);
            }
            if (std::abs(rightValue) <= epsilon)
            {
                intersection = point;
                return true;
            }
            left = right;
            leftValue = rightValue;
        }
        return false;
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
