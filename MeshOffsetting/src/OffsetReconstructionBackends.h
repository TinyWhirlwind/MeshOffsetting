#pragma once

#include "UniformGrid.h"

namespace meshoffsetting
{
    class NarrowBandSDF;
}

namespace meshoffsetting::detail
{
    CMeshO ReconstructOpenVDB(const NarrowBandSDF& field);
    CMeshO ReconstructCGALDC(const CMeshO& input, Scalarm offset, const UniformGrid& layout);
}
