/**
 * @file UniformGrid.h
 * @author zhangpingping
 * @date 2026-11-06
 * @brief
 *
 */
#ifndef MESHOFFSETTING_UNIFORM_GRID_H
#define MESHOFFSETTING_UNIFORM_GRID_H
#include "CMeshO.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>
#include <vcg/space/index/grid_util.h>
namespace meshoffsetting
{
	enum class GridNodeState
	{
		Unknown,
		NodeDistanceReady,
		NodeInvalid
	};

	struct GridNode
	{
		GridNodeState state = GridNodeState::Unknown;
		Scalarm signed_distance = 0;
		/*Scalarm unSignedDistance = 0;
		Point3m position = Point3m(0, 0, 0);
		int id = -1;*/
	};

	class UniformGrid
	{
	public:
		static constexpr int kBrickSize = 8;
		static constexpr std::size_t kBrickNodeCount = kBrickSize * kBrickSize * kBrickSize;

		UniformGrid(const Box3m& box, const Scalarm& offset, int block_size = 8, const int count = 512);
		~UniformGrid() = default;
		UniformGrid() = default;

		Point3i GetSize() const;
		Scalarm GetCellWidth() const;
		Box3m GetBox() const;

		void ResetNodes();
		void ActivateNodeRange(const Point3i& min_node, const Point3i& max_node);
		void DeactivateNodeRange(const Point3i& min_node, const Point3i& max_node);
		bool TryGetNodeDistance(const Point3i& node, Scalarm& distance) const;
		bool TryGetStoredNodeIndices(const Point3i& node, std::size_t& brick, std::size_t& local) const;
		bool IsInside(const Point3i& node) const;

		std::size_t StoredBrickCount() const;
		GridNode& StoredNode(std::size_t brick_index, std::size_t local_index);
		const GridNode& StoredNode(std::size_t brick_index, std::size_t local_index) const;
		Point3i StoredNodeCoord(std::size_t brick_index, std::size_t local_index) const;

		template <class Visitor>
		void ForEachIntersectedEdge(Scalarm isovalue, Visitor&& visitor) const;

		std::size_t NodeIndex(const Point3i& node) const;
		Point3i NodeCoord(std::size_t index) const;
		Point3m NodePosition(const Point3i& node) const;
		Point3m NodePosition(std::size_t index) const;
	private:
		struct NodeBrick
		{
			Point3i brick_coord = Point3i(0, 0, 0);
			std::array<GridNode, kBrickNodeCount> nodes;
		};

		Box3m _bbox;
		Point3m _dim;
		Point3i _size;
		Point3i _brick_grid_size;
		Point3m _voxel;
		int _cell_count = 0;
		int _block_size = 0;	
		Scalarm _cell_width = 0;
		std::vector<int> _brick_lookup;
		std::vector<NodeBrick> _bricks;

		void ComputeDimAndVoxel();
		std::size_t BrickLookupIndex(const Point3i& brick_coord) const;
		std::size_t LocalNodeIndex(const Point3i& node) const;
		int FindBrick(const Point3i& brick_coord) const;
		int GetOrCreateBrick(const Point3i& brick_coord);
	};

	template <class Visitor>
	void UniformGrid::ForEachIntersectedEdge(Scalarm isovalue, Visitor&& visitor) const
	{
		constexpr std::array<int, 3> strides{1, kBrickSize, kBrickSize * kBrickSize};
		for (const NodeBrick& brick : _bricks)
		{
			const Point3i origin = brick.brick_coord * kBrickSize;
			Point3i extent;
			std::array<const NodeBrick*, 3> neighbors{};
			for (int axis = 0; axis < 3; ++axis)
			{
				extent[axis] = std::min(kBrickSize, _size[axis] - origin[axis]);
				Point3i neighbor_coord = brick.brick_coord;
				++neighbor_coord[axis];
				const int index = FindBrick(neighbor_coord);
				if (index >= 0)
					neighbors[axis] = &_bricks[index];
			}

			for (int z = 0; z < extent.Z(); ++z)
			for (int y = 0; y < extent.Y(); ++y)
			for (int x = 0; x < extent.X(); ++x)
			{
				const int local_index = x + y * strides[1] + z * strides[2];
				const GridNode& start = brick.nodes[local_index];
				if (start.state != GridNodeState::NodeDistanceReady || !std::isfinite(start.signed_distance))
					continue;

				const Point3i local(x, y, z);
				const Scalarm d0 = start.signed_distance - isovalue;
				const bool start_inside = d0 < 0;
				for (int axis = 0; axis < 3; ++axis)
				{
					const int stride = strides[axis];
					const GridNode* end;
					if (local[axis] + 1 < extent[axis])
						end = &brick.nodes[local_index + stride];
					else if (neighbors[axis])
						end = &neighbors[axis]->nodes[local_index - (kBrickSize - 1) * stride];
					else
						continue;

					if (end->state != GridNodeState::NodeDistanceReady || !std::isfinite(end->signed_distance))
						continue;

					const Scalarm d1 = end->signed_distance - isovalue;
					if (start_inside != (d1 < 0))
						visitor(origin + local, axis, d0, d1);
				}
			}
		}
	}
}
#endif
