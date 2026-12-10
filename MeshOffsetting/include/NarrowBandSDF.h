/**
 * @file NarrowBandSDF.h
 * @author zhangpingping
 * @date 2026-11-07
 * @brief
 *
 */
#ifndef MESHOFFSETTING_NARROW_BAND_FILTER_H
#define MESHOFFSETTING_NARROW_BAND_FILTER_H
#include "CMeshO.h"
#include "FCPWClosestPointQuery.h"
#include "UniformGrid.h"

#include <cmath>
#include <vector>
namespace meshoffsetting
{

    class NarrowBandSDF
    {
        struct GridBlock
        {
            Point3i min_node;
            Point3i max_node;
            Point3m center;
            bool valid = true;
            ClosestPointResult closestPointResult;
        };

        struct StoredClosestPoint
        {
            int local_index;
            ClosestPointResult result;
        };

    public:
        NarrowBandSDF(
            const CMeshO& mesh, Scalarm offsetDistance, int nodeCount = 129,
            int blockWidth = 8, bool storeClosestPoints = false);
        ~NarrowBandSDF() = default;
        NarrowBandSDF(const NarrowBandSDF&) = delete;
        NarrowBandSDF& operator=(const NarrowBandSDF&) = delete;
        NarrowBandSDF(NarrowBandSDF&&) = delete;
        NarrowBandSDF& operator=(NarrowBandSDF&&) = delete;

        const CMeshO& GetMesh() const;
        Scalarm GetOffsetDistance() const;
        Point3i GetGridSize() const;
        Box3m GetGridBox() const;
        Scalarm GetCellWidth() const;

        bool TryGetNodeDistance(const Point3i& node_id, Scalarm& signed_distance) const;
        bool EvaluateNodeDistance(const Point3i& node_id, Scalarm& signed_distance) const;
        bool QuerySignedDistance(const Point3m& query_point, Scalarm& signed_distance) const;
        bool QuerySignedDistance(const Point3m& query_point, Scalarm& signed_distance,
                                 ClosestPointResult& closest_point) const;
        bool TryGetClosestPseudoNormal(const ClosestPointResult& closest, Point3m& normal) const;
        const ClosestPointResult* FindStoredClosestPoint(const Point3i& node) const;

        template <class Visitor>
        void ForEachStoredNodeDistance(Visitor&& visitor) const;
        template <class Visitor>
        void ForEachIntersectedEdge(Visitor&& visitor) const
        {
            _grid.ForEachIntersectedEdge(_offset_distance, visitor);
        }
        // Returns false when the closest-point cache was disabled at construction.
        template <class Visitor>
        bool ForEachStoredNodeWithClosestPoint(Visitor&& visitor) const;
        Point3m GridNodePosition(const Point3i& node) const;
    private:
        void Build();
        void CreateBlocks();
        void InitializeActiveNodes();
        void AngleWeightedPseudoNormal(CVertexO* v,Point3m& normal) const;
        void AngleWeightedPseudoNormal(const CFaceO* f,int edge_id, Point3m& normal) const;
        void SubdivideBlock(const Point3i& min_node, const Point3i& max_node,int depth);
        bool RefineFoldEdgeClosestPoint(const Point3m& point, ClosestPointResult& hit,
                                        vcg::Point3d& closest) const;
        int CheckSign(ClosestPointResult& query_result, const Point3m& center, bool& is_valid) const;
        bool IsBoxValidBySignedDistance(Scalarm signed_distance, Scalarm circumsphere_radius) const;
        void MarkNodeRangeInvalid(const Point3i& min_node, const Point3i& max_node);

        void ApplyBoundingBoxFilter();
        void ApplySignedDistanceFilter();
        void ApplyOctreeFilter();
        void ComputeRemainingNodeDistances();
    private:
        Scalarm _offset_distance = 0;
        Scalarm _cell_width = 0;
        CMeshO _mesh;

        const std::size_t _block_width = 0;
        const bool _store_closest_points;
        Scalarm _block_circumsphere_radius = 0;
        std::vector<GridBlock> _blocks;

        FCPWClosestPointQuery _closest_point_query;
        UniformGrid _grid;
        std::vector<std::vector<StoredClosestPoint>> _closest_points_by_brick;
    };
}

#include "NarrowBandSDF.inl"

#endif
