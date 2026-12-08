#include "SurfaceReconstruction.h"
#include "DualContouring.h"
#include "OffsetReconstructionBackends.h"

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
			//MC
		}
	}

	void SurfaceReconstruction::Reconstruct(const CMeshO& input, Scalarm offset, int gridNodeCount,
		OffsetReconstructionMethod method, CMeshO& output)
	{
		if (input.fn == 0 || gridNodeCount <= 3 || !std::isfinite(offset))
			throw std::invalid_argument("Offset reconstruction requires triangles, a finite offset and at least four grid nodes");

		if (method != OffsetReconstructionMethod::PaperDC && method != OffsetReconstructionMethod::OpenVDB)
			throw std::invalid_argument("Unknown offset reconstruction method");

		constexpr int blockWidth = 8;
		const NarrowBandSDF field(input, offset, gridNodeCount, blockWidth);
		if (method == OffsetReconstructionMethod::PaperDC)
		{
			CMeshO result;
			Reconstruct(field, ReconstructType::DC, result);
			output = std::move(result);
			return;
		}

		output = detail::ReconstructOpenVDB(field);
	}
}
