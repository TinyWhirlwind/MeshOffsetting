#include "CMeshO.h"
#include "Tolerance.h"
#include "NarrowBandSDF.h"
#include <vcg/space/distance3.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

namespace meshoffsetting
{
    NarrowBandSDF::NarrowBandSDF(
        const CMeshO& mesh,
        const Scalarm offsetDistance,
        int nodeCount,
        int blockWidth,
        bool storeClosestPoints) :
        _offset_distance(offsetDistance),
        _mesh(mesh),
        _block_width(blockWidth),
        _store_closest_points(storeClosestPoints)
    {
        if (nodeCount <= 3)
        {
            throw std::invalid_argument("NarrowBandSDF node count must be greater than 3");
        }
        if (blockWidth <= 0 ||
            (blockWidth & (blockWidth - 1)) != 0)
        {
            throw std::invalid_argument("NarrowBandSDF block width must be a positive power of two");
        }
        if (!std::isfinite(_offset_distance))
        {
            throw std::invalid_argument("NarrowBandSDF offset distance must be finite");
        }

        vcg::tri::UpdateBounding<CMeshO>::Box(_mesh);
        if (_mesh.fn > 0)
        {
            _mesh.face.EnableFFAdjacency();
            vcg::tri::UpdateTopology<CMeshO>::FaceFace(_mesh);
            vcg::tri::UpdateNormal<CMeshO>::PerFaceNormalized(_mesh);
            vcg::tri::UpdateNormal<CMeshO>::PerVertexAngleWeighted(_mesh);
        }

        _closest_point_query.Initialize(_mesh);
        _grid = UniformGrid(_mesh.bbox, _offset_distance, _block_width, nodeCount);
        _cell_width = _grid.GetCellWidth();
        Build();
    }

    const CMeshO& NarrowBandSDF::GetMesh() const
    {
        return _mesh;
    }

    Scalarm NarrowBandSDF::GetOffsetDistance() const
    {
        return _offset_distance;
    }

    Point3i NarrowBandSDF::GetGridSize() const
    {
        return _grid.GetSize();
    }

    Box3m NarrowBandSDF::GetGridBox() const
    {
        return _grid.GetBox();
    }

    Scalarm NarrowBandSDF::GetCellWidth() const
    {
        return _grid.GetCellWidth();
    }

    bool NarrowBandSDF::TryGetNodeDistance(
        const Point3i& node_id,
        Scalarm& signed_distance) const
    {
        return _grid.TryGetNodeDistance(node_id, signed_distance);
    }

    bool NarrowBandSDF::EvaluateNodeDistance(
        const Point3i& node_id,
        Scalarm& signed_distance) const
    {
        if (TryGetNodeDistance(node_id, signed_distance))
        {
            return true;
        }

        if (!_grid.IsInside(node_id))
        {
            return false;
        }

        return QuerySignedDistance(_grid.NodePosition(node_id), signed_distance);
    }

    bool NarrowBandSDF::QuerySignedDistance(const Point3m& query_point, Scalarm& signed_distance) const
    {
        ClosestPointResult closest_point;
        return QuerySignedDistance(query_point, signed_distance, closest_point);
    }

    bool NarrowBandSDF::QuerySignedDistance(const Point3m& query_point, Scalarm& signed_distance,
                                            ClosestPointResult& closest_point) const
    {
        closest_point = _closest_point_query.QueryClosestPoint(query_point);
        bool is_valid = true;
        int sign = CheckSign(closest_point, query_point, is_valid);
        if (!is_valid || !std::isfinite(closest_point.unsigned_distance))
        {
            return false;
        }
        signed_distance = sign * closest_point.unsigned_distance;
        return true;
    }

    const ClosestPointResult* NarrowBandSDF::FindStoredClosestPoint(const Point3i& node) const
    {
        std::size_t brick = 0;
        std::size_t local = 0;
        if (!_store_closest_points || !_grid.TryGetStoredNodeIndices(node, brick, local))
        {
            return nullptr;
        }

        const auto& entries = _closest_points_by_brick[brick];
        const auto local_index = static_cast<int>(local);
        // Results were stored in increasing local node index order.
        const auto result = std::lower_bound(entries.begin(), entries.end(), local_index,
            [](const StoredClosestPoint& entry, int target)
            {
                return entry.local_index < target;
            });
        if (result == entries.end() || result->local_index != local_index)
        {
            return nullptr;
        }
        return &result->result;
    }

    Point3m NarrowBandSDF::GridNodePosition(const Point3i& node) const
    {
        return _grid.NodePosition(node);
    }

    void NarrowBandSDF::AngleWeightedPseudoNormal(CVertexO* v, Point3m& normal) const
    {
        vcg::face::VFIterator<CMeshO::FaceType> vfi(v);
        for (; !vfi.End(); ++vfi)
        {
            auto* nf = vfi.F();
            int vid = vfi.I();
            auto v0 = nf->P(vid);
            auto v1 = nf->P((vid + 1) % 3);
            auto v2 = nf->P((vid + 2) % 3);
            auto e1 = v1 - v0;
            auto e2 = v2 - v0;
            if (e1.SquaredNorm() <= kScalarToleranceSquared ||
                e2.SquaredNorm() <= kScalarToleranceSquared)
            {
                continue; // 退化面
            }
            e1.Normalize();
            e2.Normalize();

            float cosTheta = std::clamp(e1.dot(e2), -1.0f, 1.0f);
            float theta = std::acos(cosTheta);
            normal += nf->N() * theta;
        }
    }

    void NarrowBandSDF::AngleWeightedPseudoNormal(const CFaceO* f, int edge_id, Point3m& normal) const
    {
        auto nf = f->FFp(edge_id);
        if (nf != f)
        {
            normal = f->N() + nf->N();
        }
        else
        {
            //边界边
            normal = f->N();
        }
    }

    bool NarrowBandSDF::RefineFoldEdgeClosestPoint(const Point3m& point, ClosestPointResult& hit,
                                                   vcg::Point3d& closest) const
    {
        int edge;
        switch (hit.feature)
        {
        case ClosestFeature::EdgeAB: edge = 0; break;
        case ClosestFeature::EdgeBC: edge = 1; break;
        case ClosestFeature::EdgeCA: edge = 2; break;
        default: return false;
        }

        const CFaceO& face = _mesh.face[hit.faceId];
        const CFaceO* adjacent = face.cFFp(edge);
        if (!adjacent || adjacent == &face || adjacent->IsD() || face.cN() * adjacent->cN() >= 0)
            return false;

        // Near a sharp fold, float closest-point results can land on the edge
        // even though the nearest point lies just inside one of the two faces.
        const auto query = vcg::Point3d::Construct(point);
        double best_distance = std::numeric_limits<double>::infinity();
        for (const CFaceO* candidate : {&face, adjacent})
        {
            const auto a = vcg::Point3d::Construct(candidate->cP(0));
            const auto b = vcg::Point3d::Construct(candidate->cP(1));
            const auto c = vcg::Point3d::Construct(candidate->cP(2));
            const auto ab = b - a;
            const auto ac = c - a;
            const auto normal = ab ^ ac;
            const double area_squared = normal.SquaredNorm();
            if (!(area_squared > 0))
                continue;

            const vcg::Triangle3<double> triangle(a, b, c);
            vcg::Point3d nearest;
            double distance;
            vcg::TrianglePointDistance(triangle, query, distance, nearest);
            if (!(distance < best_distance))
                continue;

            const auto ap = nearest - a;
            const double weight_b = ((ap ^ ac) * normal) / area_squared;
            const double weight_c = ((ab ^ ap) * normal) / area_squared;
            const double weight_a = 1.0 - weight_b - weight_c;
            constexpr double tolerance = kScalarTolerance;
            const unsigned int boundary = (weight_a <= tolerance ? 1u : 0u) |
                (weight_b <= tolerance ? 2u : 0u) | (weight_c <= tolerance ? 4u : 0u);
            constexpr std::array features{ClosestFeature::Face, ClosestFeature::EdgeBC,
                ClosestFeature::EdgeCA, ClosestFeature::VertexC, ClosestFeature::EdgeAB,
                ClosestFeature::VertexB, ClosestFeature::VertexA, ClosestFeature::Unknown};
            if (features[boundary] == ClosestFeature::Unknown)
                continue;

            best_distance = distance;
            closest = nearest;
            hit = {static_cast<int>(vcg::tri::Index(_mesh, candidate)), Point3m::Construct(nearest),
                static_cast<Scalarm>(distance), static_cast<Scalarm>(distance * distance), features[boundary]};
        }
        return std::isfinite(best_distance);
    }

    int NarrowBandSDF::CheckSign(ClosestPointResult& query_result, const Point3m& center, bool& is_valid) const
    {
        is_valid = true;
        if (query_result.faceId < 0 || static_cast<std::size_t>(query_result.faceId) >= _mesh.face.size())
        {
            is_valid = false;
            return 0;
        }

        // A point outside the input mesh bounds is exterior to the solid.
        if (!_mesh.bbox.IsIn(center))
        {
            return 1;
        }

        //Angle-weighted pseudonormal
        //根据查询点到网格的最近点，根据最近点的位置（点、边、面），采用三种法向，判断查询点在模型内部还是外部
        vcg::Point3d refined_closest;
        const bool refined = RefineFoldEdgeClosestPoint(center, query_result, refined_closest);
        Point3m normal;
        is_valid = TryGetClosestPseudoNormal(query_result, normal);
        if (!is_valid)
            return 0;
        if (refined)
            return (vcg::Point3d::Construct(center) - refined_closest) * vcg::Point3d::Construct(normal) > 0 ? 1 : -1;
        return (center - query_result.closest_point) * normal > 0 ? 1 : -1;
    }

    bool NarrowBandSDF::TryGetClosestPseudoNormal(const ClosestPointResult& query_result, Point3m& normal) const
    {
        if (query_result.faceId < 0 || static_cast<std::size_t>(query_result.faceId) >= _mesh.face.size())
            return false;

        const CFaceO* f = &_mesh.face[query_result.faceId];
        Point3m nf(0., 0., 0.);
        ClosestFeature type = query_result.feature;
        switch (type)
        {
        case ClosestFeature::VertexA:
            nf = f->V(0)->N();
            break;
        case ClosestFeature::VertexB:
            nf = f->V(1)->N();
            break;
        case ClosestFeature::VertexC:
            nf = f->V(2)->N();
            break;
        case ClosestFeature::EdgeAB:
            AngleWeightedPseudoNormal(f, 0, nf);
            break;
        case ClosestFeature::EdgeBC:
            AngleWeightedPseudoNormal(f, 1, nf);
            break;
        case ClosestFeature::EdgeCA:
            AngleWeightedPseudoNormal(f, 2, nf);
            break;
        case ClosestFeature::Face:
            nf = f->N();
            break;
        case ClosestFeature::Unknown:
        default:
            return false;
        }
        if (nf.SquaredNorm() <= kScalarToleranceSquared)
        {
            nf = f->N();
        }
        normal = nf;
        return true;
    }

    void NarrowBandSDF::SubdivideBlock(const Point3i& min_node, const Point3i& max_node, int depth)
    {
        if (depth == 0)
            return;
        Point3i mid_node = (min_node + max_node) / 2;
        Scalarm box_circumsphere_radius = (_grid.NodePosition(min_node) - _grid.NodePosition(mid_node)).Norm() / 2;
        for (int i = 0; i < 2; ++i)
        {
            for (int j = 0; j < 2; ++j)
            {
                for (int k = 0; k < 2; ++k)
                {
                    Point3i child_min(
                        i == 0 ? min_node.X() : mid_node.X(),
                        j == 0 ? min_node.Y() : mid_node.Y(),
                        k == 0 ? min_node.Z() : mid_node.Z());
                    Point3i child_max(
                        i == 0 ? mid_node.X() : max_node.X(),
                        j == 0 ? mid_node.Y() : max_node.Y(),
                        k == 0 ? mid_node.Z() : max_node.Z());
                    Point3m box_center = (_grid.NodePosition(child_min) + _grid.NodePosition(child_max)) / 2;

                    //判断sub_box的符号距离
                    ClosestPointResult closest_point = _closest_point_query.QueryClosestPoint(box_center);
                    bool query_ok = closest_point.faceId >= 0 && std::isfinite(closest_point.unsigned_distance);
                    if (!query_ok)
                    {
                        continue;
                    }

                    bool sign_valid = true;
                    int sign = CheckSign(closest_point, box_center, sign_valid);
                    if (!sign_valid)
                    {
                        //符号不可信不能删除
                        //MarkNodeRangeInvalid(child_min, child_max);
                        continue;
                    }

                    Scalarm signed_distance = sign * closest_point.unsigned_distance;
                    if (std::abs(signed_distance - _offset_distance) > _cell_width + box_circumsphere_radius)
                    {
                        //设置 Invalid grid nodes
                        MarkNodeRangeInvalid(child_min, child_max);
                        continue;
                    }
                    SubdivideBlock(child_min, child_max, depth - 1);
                }
            }
        }
    }

    bool NarrowBandSDF::IsBoxValidBySignedDistance(Scalarm signed_distance, Scalarm circumsphere_radius) const
    {
        Scalarm d = std::abs(_offset_distance);
        if (_offset_distance > 0)
        {
            Scalarm upper = std::min(
                -d + _cell_width + circumsphere_radius,
                d - _cell_width - circumsphere_radius);
            Scalarm lower = -d - _cell_width - circumsphere_radius;
            if (signed_distance >= lower && signed_distance <= upper)
            {
                return false;
            }
        }
        else
        {
            Scalarm upper = d + _cell_width + circumsphere_radius;
            Scalarm lower = std::max(
                d - _cell_width - circumsphere_radius,
                -d + _cell_width + circumsphere_radius);
            if (signed_distance >= lower && signed_distance <= upper)
            {
                return false;
            }
        }
        return true;
    }

    void NarrowBandSDF::MarkNodeRangeInvalid(const Point3i& min_node, const Point3i& max_node)
    {
        _grid.DeactivateNodeRange(min_node, max_node);
    }

    void NarrowBandSDF::InitializeActiveNodes()
    {
        _grid.ResetNodes();

        for (const GridBlock& block : _blocks)
        {
            if (block.valid)
            {
                _grid.ActivateNodeRange(block.min_node, block.max_node);
            }
        }

        // Invalid wins for nodes shared by valid and invalid blocks.
        for (const GridBlock& block : _blocks)
        {
            if (!block.valid)
            {
                _grid.DeactivateNodeRange(block.min_node, block.max_node);
            }
        }
    }

    void NarrowBandSDF::ComputeRemainingNodeDistances()
    {
        const std::size_t stored_brick_count = _grid.StoredBrickCount();
        if (_store_closest_points)
        {
            _closest_points_by_brick.resize(stored_brick_count);
            // Each brick gets enough space for the nodes that still need a query.
            for (std::size_t brick = 0; brick < stored_brick_count; ++brick)
            {
                std::size_t pending = 0;
                for (std::size_t local = 0; local < UniformGrid::kBrickNodeCount; ++local)
                {
                    if (_grid.StoredNode(brick, local).state == GridNodeState::Unknown)
                    {
                        ++pending;
                    }
                }
                _closest_points_by_brick[brick].resize(pending);
            }
        }

        const auto brick_count = static_cast<std::ptrdiff_t>(stored_brick_count);

#pragma omp parallel for schedule(guided, 1)
        for (std::ptrdiff_t brick_index = 0; brick_index < brick_count; ++brick_index)
        {
            const auto brick = static_cast<std::size_t>(brick_index);
            auto* closest_points = _store_closest_points ? &_closest_points_by_brick[brick] : nullptr;
            std::size_t closest_point_count = 0;
            for (std::size_t local_index = 0; local_index < UniformGrid::kBrickNodeCount; ++local_index)
            {
                Point3i node_id = _grid.StoredNodeCoord(brick, local_index);
                if (!_grid.IsInside(node_id))
                {
                    continue;
                }

                GridNode& cur_node = _grid.StoredNode(brick, local_index);
                if (cur_node.state != GridNodeState::Unknown)
                {
                    continue;
                }

                Point3m node_pos = _grid.NodePosition(node_id);
                ClosestPointResult closest_point = _closest_point_query.QueryClosestPoint(node_pos);
                bool is_valid = true;
                int sign = CheckSign(closest_point, node_pos, is_valid);
                if (!is_valid || !std::isfinite(closest_point.unsigned_distance))
                {
                    cur_node.state = GridNodeState::NodeInvalid;
                    continue;
                }

                cur_node.state = GridNodeState::NodeDistanceReady;
                cur_node.signed_distance = sign * closest_point.unsigned_distance;
                if (closest_points)
                {
                    (*closest_points)[closest_point_count++] = {
                        static_cast<int>(local_index), closest_point};
                }
            }
            if (closest_points)
            {
                closest_points->resize(closest_point_count);
            }
        }
    }


    void NarrowBandSDF::Build()
    {
        CreateBlocks();
        ApplyBoundingBoxFilter();
        ApplySignedDistanceFilter();
        InitializeActiveNodes();
        ApplyOctreeFilter();
        ComputeRemainingNodeDistances();

        _blocks.clear();
        _blocks.shrink_to_fit();
    }

    void NarrowBandSDF::CreateBlocks()
    {
        Point3i size = _grid.GetSize();

        int count_x = (size.X() - 1) / static_cast<int>(_block_width);
        int count_y = (size.Y() - 1) / static_cast<int>(_block_width);
        int count_z = (size.Z() - 1) / static_cast<int>(_block_width);
        _blocks.clear();
        _blocks.reserve(
            static_cast<std::size_t>(count_x) *
            static_cast<std::size_t>(count_y) *
            static_cast<std::size_t>(count_z));
        for (int i = 0; i < count_x; ++i)
        {
            for (int j = 0; j < count_y; ++j)
            {
                for (int k = 0; k < count_z; ++k)
                {
                    GridBlock block;
                    block.min_node = Point3i(i * _block_width,
                                            j * _block_width,
                                            k * _block_width);
                    block.max_node = Point3i((i + 1) * _block_width,
                                            (j + 1) * _block_width,
                                            (k + 1) * _block_width);
					Point3m min_point = _grid.NodePosition(block.min_node);
					Point3m max_point = _grid.NodePosition(block.max_node);
					//block.radius = (max_point - min_point).Norm() * 0.5;
					block.center = (min_point + max_point) * 0.5;
                    _blocks.push_back(block);
                }
            }
        }
    }

    //Bounding Box Filter
    void NarrowBandSDF::ApplyBoundingBoxFilter()
    {
        _block_circumsphere_radius = std::sqrt(3.0) * _cell_width * _block_width * 0.5;
        const std::ptrdiff_t block_count = static_cast<std::ptrdiff_t>(_blocks.size());

#pragma omp parallel for schedule(guided, 8)
        for (std::ptrdiff_t block_index = 0; block_index < block_count; ++block_index)
        {
            GridBlock& cubic = _blocks[static_cast<std::size_t>(block_index)];
            ClosestPointResult closest_point = _closest_point_query.QueryClosestPoint(cubic.center);
            //计算block中心点到网格的无符号距离场剔除不在窄带内的block
            bool query_ok = closest_point.faceId >= 0 && std::isfinite(closest_point.unsigned_distance);
            if (!query_ok)
            {
                cubic.valid = true;
                continue;
            }
            if (std::abs(closest_point.unsigned_distance - std::abs(_offset_distance)) > _block_circumsphere_radius + _cell_width)
            {
                cubic.valid = false;
            }
            else
            {
				cubic.valid = true;
				cubic.closestPointResult = closest_point;
            }
        }

    }

    //Signed Distance Filter
    void NarrowBandSDF::ApplySignedDistanceFilter()
    {
        for (auto& cubic : _blocks)
        {
            if (cubic.closestPointResult.faceId < 0 ||
                !std::isfinite(cubic.closestPointResult.unsigned_distance))
            {
                continue;
            }

            if (!cubic.valid)continue;
            bool sign_valid = true;
            int sign = CheckSign(cubic.closestPointResult, cubic.center, sign_valid);
            if (!sign_valid)
            {
                // An uncertain sign cannot safely reject this block.
                continue;
            }
			Scalarm signed_distance = sign * cubic.closestPointResult.unsigned_distance;
            if (!IsBoxValidBySignedDistance(signed_distance, _block_circumsphere_radius))
            {
                cubic.valid = false;
            }
        }
    }

    /*
    Octree Filter : To further exclude the invalid grid nodes
    from the narrow - band signed distance - field.
    recursively subdivide the bounding box into eight sub-boxes
    */
    void NarrowBandSDF::ApplyOctreeFilter()
    {
        int depth = 0;
        for (int size = _block_width; size > 1; size /= 2)
            ++depth;
        // Skip the final subdivision; remaining nodes are evaluated afterward.
        if (depth > 0)
            --depth;
        if (depth == 0)
            return;

        // Adjacent blocks share boundary nodes. Process eight parity groups
        // in sequence so parallel blocks never write the same node.
        std::vector<std::size_t> groups[8];
        for (std::size_t index = 0; index < _blocks.size(); ++index)
        {
            const GridBlock& cubic = _blocks[index];
            if (!cubic.valid)
                continue;
            const int group =
                ((cubic.min_node.X() / _block_width) & 1) |
                (((cubic.min_node.Y() / _block_width) & 1) << 1) |
                (((cubic.min_node.Z() / _block_width) & 1) << 2);
            groups[group].push_back(index);
        }

#pragma omp parallel
        {
            for (int group = 0; group < 8; ++group)
            {
                const std::ptrdiff_t count =
                    static_cast<std::ptrdiff_t>(groups[group].size());
#pragma omp for schedule(guided, 1)
                for (std::ptrdiff_t index = 0; index < count; ++index)
                {
                    const GridBlock& cubic = _blocks[groups[group][index]];
                    SubdivideBlock(cubic.min_node, cubic.max_node, depth);
                }
                // The implicit barrier keeps neighboring groups apart.
            }
        }

        // Valid node distances are computed once after all filters finish.
    }

}
