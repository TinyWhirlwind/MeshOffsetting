/**
 * @file IsosurfaceExtractionImpl.h
 * @author zhangpingping
 * @date 2026-12-10
 * @brief
 *
 */
#ifndef MESH_ISOSURFACE_EXTRACTION_IMPL_H
#define MESH_ISOSURFACE_EXTRACTION_IMPL_H
#include "IsosurfaceExtraction.h"
#include "base_type.h"
#include <Eigen/Core>
#include <array>
#include <vector>

class CMeshO;
namespace meshoffsetting
{
    class NarrowBandSDF;
    struct ClosestPointResult;

    struct IsosurfaceExtractionImpl
    {
        explicit IsosurfaceExtractionImpl(const NarrowBandSDF& source) : field(source) {}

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

        enum class VertexPlacement { Qef, EdgeMean };
        static constexpr int kNoVertex = -1;
        static constexpr double kInteriorFraction = 0.01;
        using ContourTriangle = std::array<int, 3>;
        using ContourQuad = std::array<int, 4>;

        struct CellSamples
        {
            Point3m minimum;
            Point3m maximum;
            Eigen::Matrix3d normalMatrix = Eigen::Matrix3d::Zero();
            Eigen::Vector3d rhs = Eigen::Vector3d::Zero();
            Eigen::Vector3d pointSum = Eigen::Vector3d::Zero();
            int sampleCount = 0;
            bool useAverage = false;
            void Add(const EdgeIntersection& sample);
        };

        class DualContouringSolver;

        std::vector<IntersectedEdge> CollectIntersectedEdges() const;
        void ReconstructDualContouring(CMeshO& output) const;
        void ReconstructSurfaceNets(CMeshO& output) const;
        void BuildIsosurfaceMesh(const std::vector<EdgeIntersection>& intersections,
            CMeshO& output, VertexPlacement placement) const;

        static Point3m ClampCellVertex(const CellSamples& samples, const Eigen::Vector3d& position,
            const Eigen::Vector3d& lower, const Eigen::Vector3d& upper);
        static void PlaceDualContouringVertex(const CellSamples& samples, const NarrowBandSDF& field,
            const Eigen::Vector3d& lower, const Eigen::Vector3d& upper, Point3m& vertex);
        static void PlaceSurfaceNetsVertex(const CellSamples& samples, const Eigen::Vector3d& lower,
            const Eigen::Vector3d& upper, Point3m& vertex);
        static int AppendContourVertex(std::vector<Point3m>& positions, const Point3m& position);
        static Point3m InteriorEdgePoint(const EdgeIntersection& edge, const Point3m& start, const Point3m& end);
        static void AppendEdgeTriangle(std::vector<ContourTriangle>& triangles, bool startInside, int a, int b, int c);
        static void AppendEdgeQuad(std::vector<ContourQuad>& quads, bool startInside, int a, int b, int c, int d);
        static void AppendDualContouringFaces(const NarrowBandSDF& field, const EdgeIntersection& sample,
            const std::array<int, 4>& cellVertices, std::vector<Point3m>& positions,
            std::vector<ContourQuad>& quads, std::vector<ContourTriangle>& triangles);
        static void AppendSurfaceNetsFace(const EdgeIntersection& sample, const std::array<int, 4>& cellVertices,
            std::vector<ContourQuad>& quads);

        const NarrowBandSDF& field;
    };
}
#endif