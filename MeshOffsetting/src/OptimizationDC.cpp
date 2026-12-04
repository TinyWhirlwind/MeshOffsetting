#include "OptimizationDC.h"
#include "DualContouring.h"

#include <vcg/space/index/aabb_binary_tree/base.h>
#include <vcg/space/intersection3.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>

namespace meshoffsetting
{
    namespace
    {
        using Triangle = vcg::Triangle3<double>;
        using Point = vcg::Point3d;
        using QuadSplit = std::array<Triangle, 2>;

        struct BoundedTriangle
        {
            Triangle triangle;
            vcg::Box3d bounds;
        };

        vcg::Box3d Bounds(const Triangle& triangle)
        {
            vcg::Box3d box;
            for (int i = 0; i < 3; ++i)
                box.Add(triangle.cP(i));
            return box;
        }

        bool Overlap(const vcg::Box3d& a, const vcg::Box3d& b)
        {
            for (int axis = 0; axis < 3; ++axis)
                if (a.max[axis] < b.min[axis] || b.max[axis] < a.min[axis])
                    return false;
            return true;
        }

        class SourceSurface
        {
        public:
            void Build(const CMeshO& mesh)
            {
                triangles.reserve(mesh.fn);
                for (const CFaceO& face : mesh.face)
                {
                    if (face.IsD())
                        continue;
                    const Triangle triangle(Point::Construct(face.cP(0)), Point::Construct(face.cP(1)),
                        Point::Construct(face.cP(2)));
                    triangles.push_back({triangle, Bounds(triangle)});
                }
                auto address = [](BoundedTriangle& triangle) { return &triangle; };
                auto bounds = [](const BoundedTriangle& triangle, vcg::Box3d& box) { box = triangle.bounds; };
                auto center = [](const BoundedTriangle& triangle, Point& point) { point = triangle.bounds.Center(); };
                if (!tree.Set(triangles.begin(), triangles.end(), address, bounds, center, 8))
                    throw std::invalid_argument("OptimizationDC requires a nonempty source surface");
            }

            bool Intersects(const Triangle& triangle) const
            {
                vcg::Box3d box = Bounds(triangle);
                // The tree stores center and half dimensions, which are rounded independently.
                for (int axis = 0; axis < 3; ++axis)
                {
                    const double scale = std::max({1.0, std::abs(tree.pRoot->boxCenter[axis]),
                        tree.pRoot->boxHalfDims[axis]});
                    const double padding = 8 * std::numeric_limits<double>::epsilon() * scale;
                    box.min[axis] -= padding;
                    box.max[axis] += padding;
                }
                return Intersects(*tree.pRoot, box, triangle);
            }

        private:
            using Tree = vcg::AABBBinaryTree<BoundedTriangle, double, int>;

            static bool Intersects(const Tree::NodeType& node, const vcg::Box3d& box, const Triangle& triangle)
            {
                if (!Overlap(box, vcg::Box3d(node.boxCenter - node.boxHalfDims, node.boxCenter + node.boxHalfDims)))
                    return false;
                if (!node.IsLeaf())
                    return Intersects(*node.children[0], box, triangle) ||
                        Intersects(*node.children[1], box, triangle);

                for (auto entry = node.oBegin; entry != node.oEnd; ++entry)
                {
                    const BoundedTriangle& source = **entry;
                    if (Overlap(box, source.bounds) && vcg::IntersectionTriangleTriangle(triangle, source.triangle))
                        return true;
                }
                return false;
            }

            std::vector<BoundedTriangle> triangles;
            Tree tree;
        };

        QuadSplit SplitQuad(const std::array<Point, 4>& corners, int first)
        {
            const Point& a = corners[first];
            const Point& b = corners[(first + 1) % 4];
            const Point& c = corners[(first + 2) % 4];
            const Point& d = corners[(first + 3) % 4];
            return {Triangle(a, b, c), Triangle(a, c, d)};
        }

        double TriangleQuality(const Triangle& triangle)
        {
            const Point a = triangle.cP(1) - triangle.cP(0);
            const Point b = triangle.cP(2) - triangle.cP(0);
            const double sumSquaredLengths = a.SquaredNorm() + b.SquaredNorm() + (a - b).SquaredNorm();
            return sumSquaredLengths > 0 ? (a ^ b).Norm() / sumSquaredLengths : 0.0;
        }
    }

    class OptimizationDC::Rules final : public DualContouring::Rules
    {
    public:
        explicit Rules(const NarrowBandSDF& field)
            : field(field), offset(field.GetOffsetDistance()), cellWidth(field.GetCellWidth())
        {
            if (offset < 0)
                source.Build(field.GetMesh());
        }

        double BisectionSeed(Scalarm left, Scalarm right) const override
        {
            return static_cast<double>(left) / (static_cast<double>(left) - right);
        }

        double QefAnchorWeight(double secondEigenvalue, int sampleCount) const override
        {
            // A single unit normal contributes at most one to the second eigenvalue.
            const double ridgeSupport = std::clamp((secondEigenvalue - 1.0) / (0.15 * sampleCount), 0.0, 1.0);
            return (0.20 - 0.19 * ridgeSupport) * sampleCount;
        }

        int ChooseSplit(const DualContouring::EdgeIntersection& edge, const std::array<Point, 4>& corners,
            bool diagonal02, bool diagonal13) const override
        {
            const QuadSplit split02 = SplitQuad(corners, 0);
            const QuadSplit split13 = SplitQuad(corners, 1);
            const bool safe02 = diagonal02 && CanUse(split02);
            const bool safe13 = diagonal13 && CanUse(split13);
            if (!safe02)
                return safe13 ? 1 : -1; // The contour code uses an edge fan if neither diagonal survives.
            if (!safe13)
                return 0;

            const double quality02 = std::min(TriangleQuality(split02[0]), TriangleQuality(split02[1]));
            const double quality13 = std::min(TriangleQuality(split13[0]), TriangleQuality(split13[1]));
            const int betterShape = quality02 >= quality13 ? 0 : 1;
            const QuadSplit& preferred = betterShape == 0 ? split02 : split13;
            const Point crossing = Point::Construct(edge.position);
            double gap = std::numeric_limits<double>::infinity();
            for (const Triangle& triangle : preferred)
            {
                double distance = 0;
                Point closest;
                vcg::TrianglePointDistance(triangle, crossing, distance, closest);
                gap = std::min(gap, distance);
            }
            if (gap <= 0.025 * cellWidth)
                return betterShape;

            const double error02 = OffsetError(split02);
            const double error13 = OffsetError(split13);
            if (error02 == error13)
                return betterShape;
            return error02 < error13 ? 0 : 1;
        }

        void ValidateInnerSurface(const CMeshO& mesh) const
        {
            if (offset >= 0 || mesh.fn == 0)
                return;

            // Also check the edge fans and the split checkerboard faces.
            int intersections = 0;
            const auto count = static_cast<int>(mesh.face.size());
#pragma omp parallel for if(count >= 1024) reduction(+:intersections) schedule(static)
            for (int i = 0; i < count; ++i)
            {
                const CFaceO& face = mesh.face[i];
                const Triangle triangle(Point::Construct(face.cP(0)), Point::Construct(face.cP(1)),
                    Point::Construct(face.cP(2)));
                if (source.Intersects(triangle))
                    ++intersections;
            }
            if (intersections != 0)
                throw std::runtime_error("OptimizationDC found " + std::to_string(intersections) +
                    " inner faces touching or crossing the original mesh. Use a finer grid.");

            // With no crossings, one point per connected component determines its side.
            std::vector<int> parent(mesh.vert.size());
            std::iota(parent.begin(), parent.end(), 0);
            const auto root = [&](int vertex)
            {
                while (parent[vertex] != vertex)
                {
                    parent[vertex] = parent[parent[vertex]];
                    vertex = parent[vertex];
                }
                return vertex;
            };
            for (const CFaceO& face : mesh.face)
            {
                for (int i = 1; i < 3; ++i)
                {
                    const int a = root(static_cast<int>(vcg::tri::Index(mesh, face.cV(0))));
                    const int b = root(static_cast<int>(vcg::tri::Index(mesh, face.cV(i))));
                    parent[std::max(a, b)] = std::min(a, b);
                }
            }
            for (int i = 0; i < static_cast<int>(parent.size()); ++i)
            {
                if (parent[i] != i)
                    continue;
                Scalarm distance = 0;
                if (!field.QuerySignedDistance(mesh.vert[i].cP(), distance) || !(distance < 0))
                    throw std::runtime_error("OptimizationDC could not verify an inner mesh component");
            }
        }

    private:
        bool CanUse(const QuadSplit& split) const
        {
            return offset >= 0 || (!source.Intersects(split[0]) && !source.Intersects(split[1]));
        }

        double OffsetError(const QuadSplit& split) const
        {
            double worst = 0;
            for (const Triangle& triangle : split)
            {
                Scalarm distance = 0;
                if (!field.QuerySignedDistance(Point3m::Construct(vcg::Barycenter(triangle)), distance) ||
                    !std::isfinite(distance))
                    return std::numeric_limits<double>::infinity();
                worst = std::max(worst, std::abs(static_cast<double>(distance) - offset));
            }
            return worst;
        }

        const NarrowBandSDF& field;
        const Scalarm offset;
        const Scalarm cellWidth;
        SourceSurface source;
    };

    void OptimizationDC::Reconstruct(const NarrowBandSDF& field, CMeshO& output)
    {
        const Rules rules(field);
        CMeshO result;
        DualContouring(field, rules).Reconstruct(result);
        rules.ValidateInnerSurface(result);
        swap(output, result);
    }
}
