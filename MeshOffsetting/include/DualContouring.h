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

#include <array>
#include <set>
#include <span>
#include <vector>
namespace meshoffsetting
{
	class OptimizationDC;

	class DualContouring
	{
	public:
		enum class RegionType
		{
			Vertex,
			Edge,
			Face,
			Unknown
		};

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
			Point3m normal{0, 0, 0};
			bool startInside = false;
		};

		struct CommonTriangle
		{
			int faceId = -1;
			ClosestFeature region0 = ClosestFeature::Unknown;
			ClosestFeature region1 = ClosestFeature::Unknown;
		};

		enum class VertexPlacement { Qef, EdgeMean };

		struct PolygonMesh
		{
			std::vector<Point3m> positions;
			std::vector<std::array<int, 4>> quads;
			std::vector<std::array<int, 3>> triangles;
		};

		DualContouring(const NarrowBandSDF& field);

	public:
		void Build();
		void Reconstruct(CMeshO& output, VertexPlacement placement = VertexPlacement::Qef,
			PolygonMesh* polygons = nullptr) const;
		const std::vector<EdgeIntersection>& GetIntersections() const;
		std::vector<IntersectedEdge> CollectIntersectedEdges();
		bool isSameTriangle(const IntersectedEdge& edge, CommonTriangle& common) const;
		void AppendFeatureVertices(std::set<int>& feature_pts, const ClosestPointResult* closest) const;
		bool SolveEdgeIntersectionUseAnalyticalSolution(
			const IntersectedEdge& edge, const CommonTriangle& common, Point3m& intersection,
			ClosestPointResult* closest = nullptr) const;
		bool SolveEdgeIntersectionUseBisectionSearch(const IntersectedEdge& edge,
			Point3m& intersection, ClosestPointResult* closest = nullptr) const;
	private:
		friend class OptimizationDC;
		struct Rules
		{
			virtual ~Rules() = default;
			virtual double BisectionSeed(Scalarm left, Scalarm right) const = 0;
			virtual bool PlaceCellVertex(std::span<const Point3m> crossings, const Point3m& minimum,
				const Point3m& maximum, bool singlePatch, Point3m& vertex) const = 0;
			virtual int ChooseSplit(const EdgeIntersection& sample, const std::array<vcg::Point3d, 4>& corners,
				const Point3m& edgePoint, bool diagonal02, bool diagonal13) const = 0;
			virtual void VerifyAuxiliaryTriangle(const Point3m& a, const Point3m& b, const Point3m& c) const = 0;
		};

		DualContouring(const NarrowBandSDF& field, const Rules& rules);
		void Initialize();

		static constexpr Scalarm kIntersectionTolerance = Scalarm(1e-5);
		struct CellQef;
		static bool IsConcaveEnvelopeVertex(const vcg::Point3d& previous, const vcg::Point3d& vertex,
			const vcg::Point3d& next, const vcg::Point3d& bottom, const vcg::Point3d& top, double tolerance);
		static bool HaveOppositeSigns(Scalarm a, Scalarm b);
		bool isSameTriangle(
			const ClosestPointResult* closest0, 
			const ClosestPointResult* closest1,
			CommonTriangle& common) const;

		struct RegionInfo
		{
			RegionType type;
			int corner;
		};
		static RegionInfo DescribeRegion(ClosestFeature region);
		static bool isSameRegion(const CommonTriangle& common);
		struct RegionExit
		{
			double alpha = 1.0;
			ClosestFeature nextRegion = ClosestFeature::Unknown;
		};
		static RegionExit FindRegionExit(const vcg::Triangle3<double>& triangle,
			const vcg::Point3d& normal, const vcg::Point3d& start, const vcg::Point3d& direction,
			double leftAlpha, ClosestFeature region);

		bool TrySolveEdgeIntersectionAnalytically(
			const Point3m& start, const Point3m& end, Scalarm f0, Scalarm f1,
			const CommonTriangle& common, Point3m& intersection, ClosestPointResult* closest) const;
		bool SolveIntersectionInRegion(
			const vcg::Point3d& start, const vcg::Point3d& end, Scalarm f0, Scalarm f1,
			const CFaceO& face, ClosestFeature region, Point3m& intersection, ClosestPointResult* closest) const;
		bool SolveIntersectionAcrossRegions(
			const vcg::Point3d& start, const vcg::Point3d& end, Scalarm f0, Scalarm f1,
			const CFaceO& face, ClosestFeature startRegion, Point3m& intersection, ClosestPointResult* closest) const;
		bool SolveZeroOffsetIntersection(const IntersectedEdge& edge, int leftFace, int rightFace,
			Point3m& intersection, ClosestPointResult* closest) const;

		const NarrowBandSDF& _nsdf;
		const Rules* _rules = nullptr;
		CMeshO _mesh;
		std::vector<EdgeIntersection> _intersections;
		std::size_t _failedIntersections = 0;
	};
}
#endif
