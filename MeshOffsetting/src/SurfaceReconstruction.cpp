#include "Hollwing.h"
#include "DualContouring.h"
#include "OffsetReconstructionBackends.h"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace meshoffsetting
{
	void Hollowing::ExtractOffsetSurface(const CMeshO& input, Scalarm offset, int gridNodeCount, CMeshO& output,
		IsosurfaceExtractionMethod method)
	{
		if (input.fn == 0 || gridNodeCount <= 3 || !std::isfinite(offset))
			throw std::invalid_argument("Offset reconstruction requires triangles, a finite offset and at least four grid nodes");

		if (method != IsosurfaceExtractionMethod::DualContouring && method != IsosurfaceExtractionMethod::SurfaceNets)
			throw std::invalid_argument("Unknown offset reconstruction method");

		constexpr int blockWidth = 8;
		const NarrowBandSDF field(input, offset, gridNodeCount, blockWidth);
		if (method == IsosurfaceExtractionMethod::DualContouring)
		{
			CMeshO result;
			DualContouring(field).Reconstruct(result);
			output = std::move(result);
			return;
		}

		output = detail::ReconstructSurfaceNets(field);
	}
}
