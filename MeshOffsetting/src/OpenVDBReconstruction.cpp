#include "OffsetReconstructionBackends.h"
#include "DualContouring.h"

#include <cmath>
#include <cstddef>
#include <vector>

namespace meshoffsetting::detail
{
    CMeshO ReconstructOpenVDB(const NarrowBandSDF& field)
    {
        std::vector<DualContouring::EdgeIntersection> intersections;
        {
            const auto edges = DualContouring::CollectIntersectedEdges(field);
            intersections.resize(edges.size());
            constexpr std::ptrdiff_t parallelEdgeThreshold = 16384;
            const auto edgeCount = static_cast<std::ptrdiff_t>(edges.size());
#pragma omp parallel for if(edgeCount >= parallelEdgeThreshold) schedule(static)
            for (std::ptrdiff_t i = 0; i < edgeCount; ++i)
            {
                const auto& edge = edges[i];
                Point3i end = edge.start;
                ++end[edge.axis];
                Point3m point = field.GridNodePosition(edge.start);
                const auto endPoint = field.GridNodePosition(end);

                // Edge values are already relative to the requested isovalue.
                const double d0 = edge.d0;
                const double t = d0 / (d0 - edge.d1);
                point[edge.axis] = static_cast<Scalarm>(std::lerp(
                    static_cast<double>(point[edge.axis]), static_cast<double>(endPoint[edge.axis]), t));
                intersections[i] = {edge.start, edge.axis, point, {0, 0, 0}, edge.d0 < 0};
            }
        }

        CMeshO output;
        DualContouring::ReconstructFromIntersections(field, intersections, output,
            DualContouring::VertexPlacement::EdgeMean);
        return output;
    }
}
