/**
 * @file FCPWClosestPointQuery.h
 * @author zhangpingping
 * @date 2026-11-18
 * @brief FCPW accelerated closest-point query for triangle meshes.
 */
#ifndef MESHOFFSETTING_FCPW_CLOSEST_POINT_QUERY_H
#define MESHOFFSETTING_FCPW_CLOSEST_POINT_QUERY_H

#include "base_type.h"

class CMeshO;

#include <limits>
#include <memory>

namespace meshoffsetting
{
    enum class ClosestFeature
    {
        VertexA = 0,
        VertexB,
        VertexC,
        Face,
        EdgeAB,
        EdgeBC,
        EdgeCA,
        Unknown,
    };

    struct ClosestPointResult
    {
        int faceId = -1;
        Point3m closest_point;
        Scalarm unsigned_distance = std::numeric_limits<Scalarm>::max();
        Scalarm unsigned_distance_squared = std::numeric_limits<Scalarm>::max();
        ClosestFeature feature = ClosestFeature::Unknown;
    };

    class FCPWClosestPointQuery
    {
    public:
        explicit FCPWClosestPointQuery(const CMeshO& mesh);
        FCPWClosestPointQuery();
        ~FCPWClosestPointQuery();

        void Initialize(const CMeshO& mesh);

        ClosestPointResult QueryClosestPoint(const Point3m& q) const;
        bool Empty() const;

    private:
        struct Impl;
        std::unique_ptr<Impl> _impl;
    };
}

#endif
