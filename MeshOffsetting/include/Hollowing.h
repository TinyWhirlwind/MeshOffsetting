/**
 * @file Hollowing.h
 * @author zhangpingping
 * @date 2026-11-30
 * @brief
 *
 */
#ifndef MESH_SURFACE_CONSTRUCTION_H
#define MESH_SURFACE_CONSTRUCTION_H
#include "NarrowBandSDF.h"
namespace meshoffsetting
{
	enum class IsosurfaceExtractionMethod
	{
		DualContouring,
		SurfaceNets
	};

	class Hollowing
	{
	public:
		/*static void GetSlicerContouring(const CMeshO& input, Scalarm offset, int gridNodeCount,
			IsosurfaceExtractionMethod method, std::vector<CMeshO>& output_layers, Scalarm layer_thickness, int n_layer);*/
		static void ExtractOffsetSurface(const CMeshO& input, Scalarm offset, int gridNodeCount, CMeshO& output,
			IsosurfaceExtractionMethod method = IsosurfaceExtractionMethod::SurfaceNets);
	};
}
#endif
