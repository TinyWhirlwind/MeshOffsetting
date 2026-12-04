#include "OffsetReconstructionBackends.h"

#include <CGAL/AABB_face_graph_triangle_primitive.h>
#include <CGAL/AABB_traits_3.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/Isosurfacing_3/Cartesian_grid_3.h>
#include <CGAL/Isosurfacing_3/Dual_contouring_domain_3.h>
#include <CGAL/Isosurfacing_3/Finite_difference_gradient_3.h>
#include <CGAL/Isosurfacing_3/Value_function_3.h>
#include <CGAL/Isosurfacing_3/dual_contouring_3.h>
#include <CGAL/Side_of_triangle_mesh.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Surface_mesh.h>
#include <tbb/parallel_for.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace meshoffsetting::detail
{
    namespace
    {
        namespace Isosurfacing = CGAL::Isosurfacing;
        using Kernel = CGAL::Simple_cartesian<double>;
        using Point = Kernel::Point_3;
        using Mesh = CGAL::Surface_mesh<Point>;
        using Primitive = CGAL::AABB_face_graph_triangle_primitive<Mesh>;
        using Tree = CGAL::AABB_tree<CGAL::AABB_traits_3<Kernel, Primitive>>;
        using Grid = Isosurfacing::Cartesian_grid_3<Kernel>;
        using Values = Isosurfacing::Value_function_3<Grid>;
        using Gradients = Isosurfacing::Finite_difference_gradient_3<Kernel>;
        using GridIndex = std::array<std::size_t, 3>;

        Mesh ToCGALMesh(const CMeshO& input)
        {
            Mesh mesh;
            std::vector<Mesh::Vertex_index> vertices(input.vert.size());
            for (std::size_t i = 0; i < input.vert.size(); ++i)
            {
                if (input.vert[i].IsD())
                    continue;
                const auto& p = input.vert[i].cP();
                vertices[i] = mesh.add_vertex(Point(p.X(), p.Y(), p.Z()));
            }
            for (const CFaceO& face : input.face)
            {
                if (face.IsD())
                    continue;
                if (mesh.add_face(vertices[vcg::tri::Index(input, face.cV(0))],
                                  vertices[vcg::tri::Index(input, face.cV(1))],
                                  vertices[vcg::tri::Index(input, face.cV(2))]) == Mesh::null_face())
                    throw std::invalid_argument("CGAL DC requires consistently oriented manifold faces");
            }
            if (mesh.is_empty() || !CGAL::is_closed(mesh))
                throw std::invalid_argument("CGAL signed offset requires a closed triangle mesh");
            return mesh;
        }

        class CachedGridSigns : public Values
        {
        public:
            using Values::operator();

            template<typename Distance>
            CachedGridSigns(const Distance& distance, const Grid& grid, const GridIndex& size, double offset)
                : Values(distance, grid), _grid(grid), _offset(offset),
                  _aboveOffset(std::nextafter(offset, std::numeric_limits<double>::infinity())),
                  _inside(size[0] * size[1] * size[2])
            {
                constexpr std::size_t blockSize = 16;
                const GridIndex blocks{
                    (size[0] + blockSize - 1) / blockSize,
                    (size[1] + blockSize - 1) / blockSize,
                    (size[2] + blockSize - 1) / blockSize
                };
                tbb::parallel_for(std::size_t(0), blocks[0] * blocks[1] * blocks[2], [&](std::size_t block)
                {
                    const GridIndex first{block % blocks[0] * blockSize,
                        block / blocks[0] % blocks[1] * blockSize,
                        block / (blocks[0] * blocks[1]) * blockSize};
                    const GridIndex last{std::min(first[0] + blockSize, size[0]),
                        std::min(first[1] + blockSize, size[1]), std::min(first[2] + blockSize, size[2])};
                    ClassifyBlock(first, last);
                });
            }

            bool Inside(const vertex_descriptor& vertex) const
            {
                return _inside[_grid.linear_index(vertex[0], vertex[1], vertex[2])] != 0;
            }

            double operator()(const vertex_descriptor& vertex) const
            {
                // CGAL needs only the sign at grid vertices. Its bisection and gradients
                // still evaluate the continuous signed distance at their query points.
                return Inside(vertex) ? _offset : _aboveOffset;
            }

        private:
            void ClassifyBlock(const GridIndex& first, const GridIndex& last)
            {
                const Point low = _grid.point(first[0], first[1], first[2]);
                const Point high = _grid.point(last[0] - 1, last[1] - 1, last[2] - 1);
                const auto halfDiagonal = (high - low) * 0.5;
                const double radius = std::sqrt(halfDiagonal.squared_length());
                const double center = Values::operator()(low + halfDiagonal) - _offset;

                // A signed distance is 1-Lipschitz. A block far enough from the
                // isovalue therefore has one sign at all of its corners.
                if (radius == 0 || std::abs(center) > radius + 1e-7)
                {
                    for (std::size_t z = first[2]; z < last[2]; ++z)
                        for (std::size_t y = first[1]; y < last[1]; ++y)
                            std::fill_n(_inside.data() + _grid.linear_index(first[0], y, z),
                                last[0] - first[0], center <= 0);
                    return;
                }

                int axis = 0;
                for (int i = 1; i < 3; ++i)
                    if (last[i] - first[i] > last[axis] - first[axis])
                        axis = i;
                const auto middle = first[axis] + (last[axis] - first[axis]) / 2;
                GridIndex lowerEnd = last;
                GridIndex upperStart = first;
                lowerEnd[axis] = upperStart[axis] = middle;
                ClassifyBlock(first, lowerEnd);
                ClassifyBlock(upperStart, last);
            }

            const Grid& _grid;
            const double _offset;
            const double _aboveOffset;
            std::vector<unsigned char> _inside;
        };

        class ActiveGridDomain : public Isosurfacing::Dual_contouring_domain_3<Grid, CachedGridSigns, Gradients>
        {
            using Base = Isosurfacing::Dual_contouring_domain_3<Grid, CachedGridSigns, Gradients>;

        public:
            ActiveGridDomain(const Grid& grid, const CachedGridSigns& signs, const Gradients& gradients)
                : Base(grid, signs, gradients), _signs(signs)
            {
            }

            template<typename Concurrency, typename Visitor>
            void for_each_edge(Visitor& visit) const
            {
                auto active = [&](const edge_descriptor& edge)
                {
                    const auto vertices = this->incident_vertices(edge);
                    if (_signs.Inside(vertices[0]) != _signs.Inside(vertices[1]))
                        visit(edge);
                };
                Base::template for_each_edge<Concurrency>(active);
            }

            template<typename Concurrency, typename Visitor>
            void for_each_cell(Visitor& visit) const
            {
                auto active = [&](const cell_descriptor& cell)
                {
                    const auto vertices = this->cell_vertices(cell);
                    const bool inside = _signs.Inside(vertices[0]);
                    if (std::any_of(vertices.begin() + 1, vertices.end(), [&](const auto& vertex)
                        { return _signs.Inside(vertex) != inside; }))
                        visit(cell);
                };
                Base::template for_each_cell<Concurrency>(active);
            }

        private:
            const CachedGridSigns& _signs;
        };
    }

    CMeshO ReconstructCGALDC(const CMeshO& input, Scalarm offset, const UniformGrid& layout)
    {
        const Mesh mesh = ToCGALMesh(input);
        Tree tree(mesh.faces_begin(), mesh.faces_end(), mesh);
        tree.build();
        tree.accelerate_distance_queries();
        const CGAL::Side_of_triangle_mesh<Mesh, Kernel> side(tree);
        const auto signedDistance = [&](const Point& point)
        {
            const double distance = std::sqrt(tree.squared_distance(point));
            return side(point) == CGAL::ON_BOUNDED_SIDE ? -distance : distance;
        };

        const auto origin = layout.GetBox().min;
        const auto nodes = layout.GetSize();
        const double width = layout.GetCellWidth();
        const GridIndex size{static_cast<std::size_t>(nodes.X()), static_cast<std::size_t>(nodes.Y()),
                             static_cast<std::size_t>(nodes.Z())};
        const Grid grid(CGAL::Bbox_3(origin.X(), origin.Y(), origin.Z(),
            origin.X() + (size[0] - 1) * width, origin.Y() + (size[1] - 1) * width,
            origin.Z() + (size[2] - 1) * width), size);

        const CachedGridSigns signs(signedDistance, grid, size, offset);
        const Gradients gradients(signedDistance, std::sqrt(grid.spacing().squared_length()) * 0.01);
        const ActiveGridDomain domain(grid, signs, gradients);
        std::vector<Point> points;
        std::vector<std::array<std::size_t, 3>> triangles;
        Isosurfacing::dual_contouring<CGAL::Parallel_tag>(domain, offset, points, triangles);

        CMeshO output;
        vcg::tri::Allocator<CMeshO>::AddVertices(output, points.size());
        vcg::tri::Allocator<CMeshO>::AddFaces(output, triangles.size());
        for (std::size_t i = 0; i < points.size(); ++i)
            output.vert[i].P() = Point3m(Scalarm(points[i].x()), Scalarm(points[i].y()), Scalarm(points[i].z()));
        for (std::size_t i = 0; i < triangles.size(); ++i)
            for (int corner = 0; corner < 3; ++corner)
                output.face[i].V(corner) = &output.vert[triangles[i][corner]];
        if (output.fn > 0)
            output.updateBoxAndNormals();
        return output;
    }
}
