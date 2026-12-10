#include "Hollowing.h"
#include "IsosurfaceExtraction.h"

#include <cmath>
#include <stdexcept>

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
		const IsosurfaceExtraction extraction(field);
		if (method == IsosurfaceExtractionMethod::DualContouring)
			extraction.ReconstructDualContouring(output);
		else
			extraction.ReconstructSurfaceNets(output);
	}
}
