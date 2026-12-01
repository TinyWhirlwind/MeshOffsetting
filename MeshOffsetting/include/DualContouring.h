/**
 * @file DualContouring.h
 * @author zhangpingping
 * @date 2026-11-30
 * @brief
 *
 */
#ifndef DUAL_CONTOURING_H
#define DUAL_CONTOURING_H
#include "NarrowBandSDF.h"

#include <vcg/space/triangle3.h>

#include <set>
#include <vector>
namespace meshoffsetting
{
	class DualContouring
	{
	public:
		struct IntersectedEdge
		{
			Point3i start;
			int axis;
			Scalarm d0;
			Scalarm d1;
			// Borrowed from the field's cache and valid while the field is alive.
			const ClosestPointResult* closest0 = nullptr;
			const ClosestPointResult* closest1 = nullptr;
		};

		struct EdgeIntersection
		{
			Point3i start;
			int axis;
			Point3m position;
		};

		DualContouring(const NarrowBandSDF& field);

	public:
		void Build();
		const std::vector<EdgeIntersection>& GetIntersections() const;
		std::vector<IntersectedEdge> CollectIntersectedEdges();
		bool isSameTriangle(const IntersectedEdge& edge, int& faceId) const;
		void AppendFeatureVertices(std::set<int>& feature_pts, const ClosestPointResult* closest) const;
		bool SolveEdgeIntersectionUseAnalyticalSolution(
			const IntersectedEdge& edge, int faceId, Point3m& intersection) const;
		bool SolveEdgeIntersectionUseBisectionSearch(const IntersectedEdge& edge, Point3m& intersection) const;
	private:
		static bool HaveOppositeSigns(Scalarm a, Scalarm b);
		static ClosestFeature ClassifyTriangleRegion(const vcg::Triangle3<double>& triangle,
		                                            const vcg::Point3d& normal,
		                                            const vcg::Point3d& point);
		bool isSameTriangle(const ClosestPointResult* closest0, const ClosestPointResult* closest1,
		                    int& faceId) const;
		bool TrySolveEdgeIntersectionAnalytically(
			const Point3m& start, const Point3m& end, Scalarm f0, Scalarm f1,
			int faceId, Point3m& intersection) const;

		const NarrowBandSDF& _nsdf;
		CMeshO _mesh;
		std::vector<EdgeIntersection> _intersections;
	};
}
#endif
