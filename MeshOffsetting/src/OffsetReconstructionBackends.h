#pragma once

#include "UniformGrid.h"

namespace meshoffsetting::detail
{
    CMeshO ReconstructOpenVDB(const CMeshO& input, Scalarm offset, Scalarm voxelSize);
    CMeshO ReconstructCGALDC(const CMeshO& input, Scalarm offset, const UniformGrid& layout);
}
