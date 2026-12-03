#include "SurfaceReconstruction.h"
#include "DualContouring.h"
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
}
