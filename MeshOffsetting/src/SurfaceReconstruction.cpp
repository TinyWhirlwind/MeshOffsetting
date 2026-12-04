#include "SurfaceReconstruction.h"
#include "DualContouring.h"
#include "OffsetReconstructionBackends.h"
#include "OptimizationDC.h"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace meshoffsetting
{
	void SurfaceReconstruction::Reconstruct(
		const NarrowBandSDF& field,
		ReconstructType type,
		CMeshO& output)
	{
		if (type == ReconstructType::DC)
		{
			DualContouring(field).Reconstruct(output);
		}
		else
		{

		}
	}

	void SurfaceReconstruction::Reconstruct(const CMeshO& input, Scalarm offset, int gridNodeCount,
		OffsetReconstructionMethod method, CMeshO& output)
	{
		if (input.fn == 0 || gridNodeCount <= 3 || !std::isfinite(offset))
			throw std::invalid_argument("Offset reconstruction requires triangles, a finite offset and at least four grid nodes");

		constexpr int blockWidth = 8;
		if (method == OffsetReconstructionMethod::OptimizationDC)
		{
			const NarrowBandSDF field(input, offset, gridNodeCount, blockWidth);
			OptimizationDC::Reconstruct(field, output);
			return;
		}
		if (method == OffsetReconstructionMethod::PaperDC)
		{
			const NarrowBandSDF field(input, offset, gridNodeCount, blockWidth);
			CMeshO result;
			Reconstruct(field, ReconstructType::DC, result);
			output = std::move(result);
			return;
		}

		Box3m bounds;
		for (const auto& vertex : input.vert)
			if (!vertex.IsD())
				bounds.Add(vertex.cP());
		const UniformGrid layout(bounds, offset, blockWidth, gridNodeCount);

		switch (method)
		{
		case OffsetReconstructionMethod::OpenVDB:
			output = detail::ReconstructOpenVDB(input, offset, layout.GetCellWidth());
			return;
		case OffsetReconstructionMethod::CGALDC:
#ifdef MESHOFFSET_HAS_CGAL_DC
			output = detail::ReconstructCGALDC(input, offset, layout);
			return;
#else
			throw std::runtime_error("CGAL DC requires CGAL 6.2 or newer. Set CGAL_DIR and rebuild MeshOffset.");
#endif
		default:
			throw std::invalid_argument("Unknown offset reconstruction method");
		}
	}
}
