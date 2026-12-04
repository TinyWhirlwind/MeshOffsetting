/**
 * @file SurfaceReconstruction.h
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
	enum class ReconstructType
	{
		DC,
		MC
	};

	enum class OffsetReconstructionMethod
	{
		PaperDC,
		OpenVDB,
		CGALDC,
		OptimizationDC
	};

	class SurfaceReconstruction
	{
	public:
		static void Reconstruct(const NarrowBandSDF& field, ReconstructType type, CMeshO& output);
		static void Reconstruct(const CMeshO& input, Scalarm offset, int gridNodeCount,
			OffsetReconstructionMethod method, CMeshO& output);
	};
}
#endif
