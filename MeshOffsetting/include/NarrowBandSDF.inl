namespace meshoffsetting
{
    template <class Visitor>
    void NarrowBandSDF::ForEachStoredNodeDistance(Visitor&& visitor) const
    {
        const std::size_t brickCount = _grid.StoredBrickCount();
        for (std::size_t brick = 0; brick < brickCount; ++brick)
        {
            for (std::size_t local = 0; local < UniformGrid::kBrickNodeCount; ++local)
            {
                const GridNode& node = _grid.StoredNode(brick, local);
                if (node.state != GridNodeState::NodeDistanceReady ||
                    !std::isfinite(node.signed_distance))
                {
                    continue;
                }

                visitor(_grid.StoredNodeCoord(brick, local), node.signed_distance);
            }
        }
    }

    // Returns false when the closest-point cache was disabled at construction.
    template <class Visitor>
    bool NarrowBandSDF::ForEachStoredNodeWithClosestPoint(Visitor&& visitor) const
    {
        if (!_store_closest_points)
        {
            return false;
        }

        for (std::size_t brick = 0; brick < _closest_points_by_brick.size(); ++brick)
        {
            for (const StoredClosestPoint& entry : _closest_points_by_brick[brick])
            {
                const auto local = static_cast<std::size_t>(entry.local_index);
                visitor(_grid.StoredNodeCoord(brick, local),
                    _grid.StoredNode(brick, local), entry.result);
            }
        }
        return true;
    }
}
