#include "OffsetReconstructionBackends.h"
#include "Hollowing.h"

#include <stdexcept>

namespace meshoffsetting::detail
{
    CMeshO ReconstructOpenVDB(const CMeshO& input, Scalarm offset, Scalarm voxelSize)
    {
        constexpr float band = 3.0f;
        const auto params = MeshToGridParams{}
            .voxel_scale(1.0f / voxelSize)
            .exterior_bandwidth(band)
            .interior_bandwidth(band);

        CMeshO mesh(input);
        mesh.face.EnableFFAdjacency();
        const auto grid = mesh_to_grid(mesh, params);
        if (!grid)
            throw std::runtime_error("OpenVDB could not voxelize the input mesh");

        const float offsetVoxels = offset / voxelSize;
        const auto sdf = redistance_grid(*grid, 0.0f,
            band + std::max(0.0f, offsetVoxels), band + std::max(0.0f, -offsetVoxels));
        if (!sdf)
            throw std::runtime_error("OpenVDB could not rebuild the signed distance field");

        return grid_to_mesh(*sdf, offset);
    }
}
