#include "IsosurfaceExtraction.h"
#include "IsosurfaceExtractionDetail.h"
#include "NarrowBandSDF.h"

#include <cmath>
#include <cstddef>

namespace meshoffsetting
{
    using Impl = IsosurfaceExtractionImpl;
    using EdgeIntersection = Impl::EdgeIntersection;
    using CellSamples = Impl::CellSamples;
    using ContourQuad = Impl::ContourQuad;
    void Impl::PlaceSurfaceNetsVertex(const CellSamples& samples, const Eigen::Vector3d& lower,
        const Eigen::Vector3d& upper, Point3m& vertex)
    {
        const Eigen::Vector3d mean = (samples.pointSum / samples.sampleCount).cwiseMax(lower).cwiseMin(upper);
        vertex = ClampCellVertex(samples, mean, lower, upper);
    }

    void Impl::AppendSurfaceNetsFace(const EdgeIntersection& sample, const std::array<int, 4>& cellVertices,
        std::vector<ContourQuad>& quads)
    {
        AppendEdgeQuad(quads, sample.startInside, cellVertices[0], cellVertices[1], cellVertices[2], cellVertices[3]);
    }

    void IsosurfaceExtractionImpl::ReconstructSurfaceNets(CMeshO& output) const
    {
        std::vector<EdgeIntersection> intersections;
        {
            const auto crossedEdges = CollectIntersectedEdges();
            intersections.resize(crossedEdges.size());
            constexpr std::ptrdiff_t parallelEdgeThreshold = 16384;
            const auto edgeCount = static_cast<std::ptrdiff_t>(crossedEdges.size());
#pragma omp parallel for if(edgeCount >= parallelEdgeThreshold) schedule(static)
            for (std::ptrdiff_t i = 0; i < edgeCount; ++i)
            {
                const auto& edge = crossedEdges[i];
                Point3i end = edge.start;
                ++end[edge.axis];
                Point3m point = field.GridNodePosition(edge.start);
                const auto endPoint = field.GridNodePosition(end);

                // Edge values are already relative to the requested isovalue.
                const double d0 = edge.d0;
                const double t = d0 / (d0 - edge.d1);
                point[edge.axis] = static_cast<Scalarm>(std::lerp(
                    static_cast<double>(point[edge.axis]), static_cast<double>(endPoint[edge.axis]), t));
                intersections[i] = { edge.start, edge.axis, point, {0, 0, 0}, edge.d0 < 0 };
            }
        }

        BuildIsosurfaceMesh(intersections, output, VertexPlacement::EdgeMean);
    }
}
