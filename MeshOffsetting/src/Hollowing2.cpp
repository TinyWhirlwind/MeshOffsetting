
亚克力或拉丝铝板
#include "SlicerSDF.h"
#include "Tolerance.h"

#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>

namespace meshoffsetting
{
    namespace
    {
        Scalarm TreatZeroAsOutside(Scalarm value)
        {
            if (value == 0)
            {
                value = kScalarTolerance;
            }
            return value;
        }
    }

    SlicerSDF::SlicerSDF(const CMeshO& mesh, Scalarm offset) :
        _nsdf(mesh, offset),
        _offset(offset)
    {
        UniformGrid* grid = _nsdf.GetGird();
        if (grid == nullptr)
        {
            return;
        }

        _bbox = grid->GetBox();
        _grid_size = grid->GetSize();
        _cell_width = grid->GetCellWidth();

        if (_grid_size.X() < 2 || _grid_size.Y() < 2 || _grid_size.Z() < 1 ||
            !std::isfinite(_cell_width) || _cell_width <= Scalarm(0))
        {
            throw std::runtime_error("Invalid uniform grid for SDF slicing");
        }

        _plane_grid.Resize(_grid_size.X(), _grid_size.Y());
    }

    void SlicerSDF::StartSlicerOne(int layer, Scalarm layer_thickness)
    {
        if (layer < 0 || !std::isfinite(layer_thickness) ||
            layer_thickness <= Scalarm(0))
        {
            return;
        }
        const Scalarm slicer_z = _bbox.min.Z() + layer * layer_thickness;
        std::vector<SliceLayer> new_layers;
        SliceLayer slice_layer;
        if (BuildSliceLayer(slicer_z, slice_layer))
        {
            new_layers.push_back(std::move(slice_layer));
        }

        _slice_layers.swap(new_layers);
    }

    void SlicerSDF::StartSlicerAll(int layer_count)
    {
        Scalarm layer_thickness = (Scalarm)(_bbox.max.Z() - _bbox.min.Z()) / layer_count;
        if (layer_count < 0 || !std::isfinite(layer_thickness) ||
            layer_thickness <= Scalarm(0))
        {
            return;
        }

        std::vector<SliceLayer> new_layers;
        new_layers.reserve(static_cast<std::size_t>(layer_count));

        const Scalarm z_min = _bbox.min.Z();
        const Scalarm z_max = _bbox.max.Z();
        for (int layer = 0; layer < layer_count; ++layer)
        {
            const Scalarm slicer_z = _bbox.min.Z() + layer * layer_thickness;

            if (!std::isfinite(slicer_z))
            {
                return;
            }

            if (slicer_z < z_min - kScalarTolerance)
            {
                continue;
            }

            if (slicer_z > z_max + kScalarTolerance)
            {
                break;
            }

            SliceLayer slice_layer;
            if (BuildSliceLayer(slicer_z, slice_layer))
            {
                new_layers.push_back(std::move(slice_layer));
            }
        }

        _slice_layers.swap(new_layers);
    }

    bool SlicerSDF::BuildSliceLayer(Scalarm slicer_z, SliceLayer& layer)
        展开
        /**
         * @file SlicerSDF.h
         * @author zhangpingping
         * @date 2026-11-12
         * @brief Extract planar contours from a narrow-band signed distance field.
         */
#ifndef MESHOFFSETTING_SLICER_SDF_H
#define MESHOFFSETTING_SLICER_SDF_H

#include "NarrowBandSDF.h"

#include <algorithm>
#include <cstddef>
#include <vector>

        namespace meshoffsetting
    {
        class SlicerSDF
        {
        public:
            using Contour = std::vector<Point3m>;
            using Contours = std::vector<Contour>;

            struct SliceLayer
            {
                Scalarm z = Scalarm(0);
                Contours contours;
            };

            SlicerSDF(const CMeshO& mesh, Scalarm offset);
            ~SlicerSDF() = default;

            void StartSlicerOne(int layer, Scalarm layer_thickness);
            void StartSlicerAll(int layer_count);

            const std::vector<SliceLayer>& GetSliceLayers() const noexcept
            {
                return _slice_layers;
            }

        private:
            struct PlaneField
            {
                std::vector<std::vector<Scalarm>> values;
                std::vector<std::vector<bool>> valid;

                void Reset()
                {
                    for (auto& row : values)
                    {
                        std::fill(row.begin(), row.end(), Scalarm(0));
                    }

                    for (auto& row : valid)
                    {
                        std::fill(row.begin(), row.end(), false);
                    }
                }

                void Resize(int size_x, int size_y)
                {
                    values.assign(
                        size_x,
                        std::vector<Scalarm>(size_y, Scalarm(0)));

                    valid.assign(
                        size_x,
                        std::vector<bool>(size_y, false));
                }
            };

            struct ContourNode
            {
                Point3m point{ 0, 0, 0 };
                std::vector<std::size_t> neighbours;
            };

            bool BuildSliceLayer(Scalarm slicer_z, SliceLayer& layer);
            bool SamplePlane(Scalarm slicer_z);
            Contours ExtractContours(Scalarm slicer_z) const;

        private:
            NarrowBandSDF _nsdf;
            Scalarm _offset = Scalarm(0);
            Scalarm _cell_width = Scalarm(0);
            Point3i _grid_size{ 0, 0, 0 };
            Box3m _bbox;
            PlaneField _plane_grid;
            std::vector<SliceLayer> _slice_layers;
        };
    }

#endif
    展开
        可以优化，而且建议先解决“误删节点”，再追求多线程速度。你现在最大的风险不是算得慢，而是 Filter 很快地把正确节点删掉。
        1. 手写最近点查询
        当前最值得改的几处：
        SSVH 每个叶节点只有一个三角形，[SSVH.cpp(line 247)](D: / AppData / MyProject / MeshOffsetting / MeshOffsetting / src / SSVH.cpp : 247)。改成每叶 4～8 个面，树更小，RSS 测试次数更少。
        当前用平均点划分，可能出现左右极不平衡。改成主轴投影的中位数划分，保证接近一半一半。
        查询过程中全部比较距离平方，最后得到结果时再 sqrt()。目前每测试一个 RSS、每测试一个三角形都开平方，开销很大。
        构建时缓存三角形的 A、AB、AC、中心点，不要每个 Grid Node 查询时重复计算。
        SSVH 不要再保存一份完整 _mesh，它和 NarrowBandSDF::_mesh 现在重复复制了。SSVH 保存指向 NarrowBand 网格的只读指针即可。
        最近点函数已经知道结果落在顶点、边还是面，应直接写入 ClosestPointResult，不要之后再通过 u、v 猜一次。
        如果不要求继续手写，直接换 FCPW 最省时间。它就是用于快速点到三角网格最近点查询的 C++ 库。FCPW 官方项目
        2. 伪法向
        稳定性首先取决于输入网格：
        合并重复顶点
        → 删除无引用点和退化面
        → Compact
        → 检查封闭性和非流形边
        → 统一面朝向
        → 建立 VF / FF 邻接
        → 计算法向
        然后做两项优化：
        顶点伪法向预计算一次，不要每次查询都遍历 VF 邻接并调用 acos()。
        你的 updateBoxAndNormals() 已经计算了角度加权顶点法向，因此顶点情况可以直接读取 v->N()。
        边伪法向也可以预计算为两个相邻面法向之和。
        CheckSign() 遇到零法向、非有限法向或者非流形位置时，不要直接判定为负数，应返回 Uncertain。
        对于脏网格，可以只在 Uncertain 时使用 Fast Winding Number 回退。libigl 官方也说明伪法向要求封闭网格，而 winding number 对问题网格更稳。libigl Signed Distance
        3. 三个 Filter
        建议给 Block 使用三种状态：
        Candidate           可能有效
        DefinitelyInvalid   数学上确定无效
        Uncertain           查询失败或符号不可信
        关键原则：
        只有 DefinitelyInvalid 才能调用 MarkNodeRangeInvalid()。
        具体处理：
        Bounding Box Filter 使用无符号距离，最可靠，保留。
        如果最近点查询失败、距离是 NaN / Inf，必须设置为 Uncertain，不能删除。
        Signed Distance Filter 依赖符号。在伪法向修好以前，可以暂时关闭它；虽然保留节点更多，但不会挖出缺口。
        Octree 每个子块都根据自己的 child_min 和 child_max 计算实际外接球半径。
        最终候选窄带额外保留一层 Grid Cell，确保 Marching Squares 所需的四个角以及 Z 插值两层都有距离。
        每个 Filter 输出统计信息，例如保留 Block 数和删除节点数，方便找到究竟是哪一步开始产生缺口。
        你图里的连续缺口，很可能就是 Signed Filter 或 Octree 根据错误符号提前执行了 MarkNodeRangeInvalid()。
        4. 513³ 网格
        513³ = 135, 005, 697 个节点。当前最坏情况大约是：
        _nodes：约 1.0 GiB。
        _distance_cache：约 515 MiB。
        _distance_cached：约 129 MiB。
        needed_nodes：约 129 MiB。
        node_indices 最坏还可能超过 1 GiB。
        峰值可能超过 2.7 GiB。
        最有效的优化是：
        先用 257³：节点数约为 513³ 的八分之一。
        使用 129³：节点数约为 513³ 的六十四分之一。
        不要创建全部节点再标记为无效。只为最终保留的 8×8×8 Active Block 分配距离。
        ComputeRemainingNodeDistances() 只遍历 Active Block 中的节点，不再扫描全部 N³。
        切片只需要相邻两个 Z 平面，所以只缓存两个 X×Y 平面，不需要 _distance_cache 保存整个三维网格。
        [UniformGrid::GetNodes(line 99)](D: / AppData / MyProject / MeshOffsetting / MeshOffsetting / src / UniformGrid.cpp : 99) 不要按值返回，否则 513³ 会复制约 1 GiB；应返回 const std::vector<GridNode>&。
        main.cpp 中的切层结果也使用 const auto& result = sdf.GetLayers()，避免再次复制。
        建议实施顺序：
        网格焊点、封闭性和法向朝向检查。
        预计算顶点 / 边伪法向，并让不确定符号不参与剪枝。
        SSVH 每叶改为 4 或 8 个面，使用距离平方。
        给窄带增加一层 Cell 的安全范围。
        改成 Active Block 存储。
        最后做双 Z 平面流式切片。

        github.com
        GitHub - rohan - sawhney / fcpw: fast distance and ray intersection queries
        fast distance and ray intersection queries.Contribute to rohan - sawhney / fcpw development by creating an account on GitHub.
        我打算先把现有实现不对的修正
        然后替换SSVH库，替换为更快的点到三角网格的最近距离查询
        最后检查Filter的正确性
        再检查闭合轮廓输出
#include "CMeshO.h"
#include "Tolerance.h"
#include <wrap/io_trimesh/export_ply.h>
#include <wrap/io_trimesh/import_stl.h>
#include <wrap/io_trimesh/import_obj.h>
#include <vcg/complex/algorithms/clean.h>
#include <algorithm>
#include <cmath>
#include <functional>
#include <queue>
#include <unordered_map>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include <openvdb/Tree/tree.h>
#include <openvdb/openvdb.h>
#include <openvdb/tools/MeshToVolume.h>
#include <openvdb/tools/Composite.h>
#include <openvdb/tools/LevelSetRebuild.h>
#include <openvdb/tools/FastSweeping.h> 
#include <openvdb/tools/Morphology.h>  
        using namespace meshoffsetting;

    struct HollowingConfig
    {
        Scalarm min_thickness = 2.;
        Scalarm quality = 0.5;
        Scalarm closing_distance = 0.5;
        bool enabled = true;
    };

    struct VoxelGrid
    {
        openvdb::FloatGrid grid;

        explicit VoxelGrid(openvdb::FloatGrid&& g)
            : grid(std::move(g))
        {
        }

        explicit VoxelGrid(const openvdb::FloatGrid& g)
            : grid(g)
        {
        }
    };

    struct VoxelGridDeleter
    {
        void operator()(VoxelGrid* ptr) const
        {
            delete ptr;
        }
    };

    using VoxelGridPtr = std::unique_ptr<VoxelGrid, VoxelGridDeleter>;

    struct Interior
    {
        CMeshO mesh;
        VoxelGridPtr gridptr;

        double iso_surface = 0.0;
        double thickness = 0.0;
        double full_narrowb = 2.0;
    };

    struct InteriorDeleter
    {
        void operator()(Interior* p) const
        {
            delete p;
        }
    };

    using InteriorPtr = std::unique_ptr<Interior, InteriorDeleter>;

    using Transform3d = Eigen::Transform<double, 3, Eigen::Affine, Eigen::DontAlign>;

    class MeshToGridParams {
        Scalarm              m_voxel_scale = 1.f;
        Scalarm              m_exteriorBandWidth = 3.0f;
        Scalarm              m_interiorBandWidth = 3.0f;

        std::function<bool(int)> m_statusfn;

    public:
        MeshToGridParams& voxel_scale(Scalarm v) { m_voxel_scale = v; return *this; }
        MeshToGridParams& exterior_bandwidth(Scalarm v) { m_exteriorBandWidth = v; return *this; }
        MeshToGridParams& interior_bandwidth(Scalarm v) { m_interiorBandWidth = v; return *this; }
        MeshToGridParams& statusfn(std::function<bool(int)> fn) { m_statusfn = fn; return *this; }

        Scalarm voxel_scale() const noexcept { return m_voxel_scale; }
        Scalarm exterior_bandwidth() const noexcept { return m_exteriorBandWidth; }
        Scalarm interior_bandwidth() const noexcept { return m_interiorBandWidth; }
        const std::function<bool(int)>& statusfn() const noexcept { return m_statusfn; }
    };

    class TriangleMeshDataAdapter {
    public:
        const CMeshO& its;
        Transform3d trafo;

        size_t polygonCount() const { return its.face.size(); }
        size_t pointCount() const { return its.vert.size(); }
        size_t vertexCount(size_t) const { return 3; }

        // Return position pos in local grid index space for polygon n and vertex v
        // The actual mesh will appear to openvdb as scaled uniformly by voxel_size
        // And the voxel count per unit volume can be affected this way.
        void getIndexSpacePoint(size_t faceIndex, size_t vertexIndex, openvdb::Vec3d& pos) const
        {
            const auto& face = its.face[faceIndex];
            const auto* vertex = face.V(vertexIndex);

            Eigen::Vector3d p(
                vertex->P()[0],
                vertex->P()[1],
                vertex->P()[2]);

            p = trafo * p;
            pos = openvdb::Vec3d(p.x(), p.y(), p.z());
        }

        TriangleMeshDataAdapter(const CMeshO& m, const Transform3d tr = Transform3d::Identity())
            : its{ m }, trafo{ tr } {
        }
    };

    Scalarm its_volume(const CMeshO& mesh)
    {
        if (mesh.vert.empty() || mesh.face.empty())
            return 0.0;

        const Point3m reference = mesh.face.front().P(0);
        Scalarm volume = 0.0;

        for (const auto& face : mesh.face) {
            const Point3m u = face.P(1) - face.P(0);
            const Point3m v = face.P(2) - face.P(0);
            const Point3m cross = u ^ v;

            // 有向四面体体积；需要输入网格面绕序一致。
            volume += Scalarm(cross * (face.P(0) - reference)) / 6.0;
        }

        return volume;
    }

    Scalarm get_voxel_scale(double mesh_volume, const HollowingConfig& hc = {})
    {
        static constexpr Scalarm MIN_SAMPLES_IN_WALL = 3.5;
        static constexpr Scalarm MAX_OVERSAMPL = 8.;
        static constexpr Scalarm UNIT_VOLUME = 500000;

        Scalarm sc_divider = std::max(1.0, (mesh_volume / UNIT_VOLUME));
        Scalarm min_oversampl = std::max(MIN_SAMPLES_IN_WALL / hc.min_thickness, Scalarm(1));
        Scalarm max_oversampl_scaled = std::max(min_oversampl, MAX_OVERSAMPL / sc_divider);
        auto   voxel_scale = min_oversampl + (max_oversampl_scaled - min_oversampl) * hc.quality;

        std::cout << "Hollowing: max oversampl will be: " << max_oversampl_scaled;
        std::cout << "Hollowing: voxel scale will be: " << voxel_scale;
        std::cout << "Hollowing: mesh volume is: " << mesh_volume;
        return voxel_scale;
    }

    std::vector<CMeshO> split_mesh(const CMeshO& mesh)
    {
        CMeshO work = mesh;
        vcg::tri::UpdateTopology<CMeshO>::FaceFace(work);
        const std::size_t face_count = work.face.size();

        std::unordered_map<const CFaceO*, std::size_t> face_index;
        face_index.reserve(face_count);

        for (std::size_t i = 0; i < face_count; ++i) {
            if (!work.face[i].IsD())
                face_index.emplace(&work.face[i], i);
        }

        std::vector<unsigned char> visited(face_count, 0);
        std::vector<CMeshO> parts;

        for (std::size_t seed = 0; seed < face_count; ++seed) {
            if (work.face[seed].IsD() || visited[seed])
                continue;

            // BFS 收集一个 edge-connected 面片。
            std::queue<std::size_t> pending;
            std::vector<std::size_t> component;
            visited[seed] = 1;
            pending.push(seed);

            while (!pending.empty()) {
                const std::size_t fi = pending.front();
                pending.pop();
                component.push_back(fi);

                const CFaceO& face = work.face[fi];

                // 三角面有三条边；FFp(e) 是共享第 e 条边的邻面。
                for (int e = 0; e < 3; ++e) {
                    const CFaceO* neighbor = face.FFp(e);
                    if (!neighbor || neighbor->IsD())
                        continue;

                    auto it = face_index.find(neighbor);
                    if (it == face_index.end() || visited[it->second])
                        continue;

                    visited[it->second] = 1;
                    pending.push(it->second);
                }
            }

            // 将这个面片复制成独立网格，并复用面片内部共享的顶点。
            parts.emplace_back();
            CMeshO& part = parts.back();
            std::unordered_map<const CVertexO*, typename CMeshO::VertexPointer> vertex_map;

            for (std::size_t fi : component) {
                const CFaceO& src_face = work.face[fi];
                typename CMeshO::VertexPointer dst_vertices[3];

                for (int k = 0; k < 3; ++k) {
                    const CVertexO* src_vertex = src_face.V(k);
                    auto it = vertex_map.find(src_vertex);

                    if (it == vertex_map.end()) {
                        auto new_vertex =
                            vcg::tri::Allocator<CMeshO>::AddVertex(part, src_vertex->P());

                        it = vertex_map.emplace(src_vertex, &*new_vertex).first;
                    }

                    dst_vertices[k] = it->second;
                }

                vcg::tri::Allocator<CMeshO>::AddFace(
                    part, dst_vertices[0], dst_vertices[1], dst_vertices[2]);
            }
        }

        return parts;
    }

    VoxelGridPtr make_voxelgrid(openvdb::FloatGrid&& grid)
    {
        VoxelGrid* ptr = new VoxelGrid(std::move(grid));
        return VoxelGridPtr{ ptr };
    }

    VoxelGridPtr make_voxelgrid(const openvdb::FloatGrid& grid)
    {
        return VoxelGridPtr(new VoxelGrid(grid));
    }

    float get_voxel_scale(const VoxelGrid& vgrid)
    {
        try {
            return vgrid.grid.metaValue<float>("voxel_scale");
        }
        catch (...) {
            return 1.f;
        }
    }

    VoxelGridPtr mesh_to_grid(
        const CMeshO& mesh,
        const MeshToGridParams& params = {})
    {
        if (mesh.vert.empty() || mesh.face.empty())
            return {};

        const double voxelScale = params.voxel_scale();
        if (!(voxelScale > 0.0) || !std::isfinite(voxelScale))
            return {};

        openvdb::initialize();

        std::vector<CMeshO> meshparts = split_mesh(mesh);

        auto it = std::remove_if(
            meshparts.begin(), meshparts.end(),
            [](const CMeshO& part) {
                const double volume = its_volume(part);
                return !std::isfinite(volume) ||
                    volume <= double(kScalarTolerance);
            });
        meshparts.erase(it, meshparts.end());

        Transform3d trafo = Transform3d::Identity();
        trafo.prescale(voxelScale);

        auto voxelize = [&](const CMeshO& part) {
            return openvdb::tools::meshToVolume<openvdb::FloatGrid>(
                TriangleMeshDataAdapter{ part, trafo },
                openvdb::math::Transform{},
                params.exterior_bandwidth(),
                params.interior_bandwidth());
            };

        openvdb::FloatGrid::Ptr grid;

        if (meshparts.empty()) {
            grid = voxelize(mesh);
        }
        else {
            std::vector<openvdb::FloatGrid::Ptr> subgrids(meshparts.size());

#pragma omp parallel for schedule(dynamic) if(meshparts.size() > 1)
            for (std::ptrdiff_t i = 0;
                i < static_cast<std::ptrdiff_t>(meshparts.size());
                ++i) {
                subgrids[static_cast<size_t>(i)] =
                    voxelize(meshparts[static_cast<size_t>(i)]);
            }

            for (auto& subgrid : subgrids) {
                if (!subgrid)
                    continue;

                if (grid)
                    openvdb::tools::csgUnion(*grid, *subgrid);
                else
                    grid = std::move(subgrid);
            }
        }

        if (!grid)
            return {};

        grid->transform().preScale(1.0 / voxelScale);
        grid->insertMeta(
            "voxel_scale",
            openvdb::FloatMetadata(float(voxelScale)));

        return make_voxelgrid(std::move(*grid));
    }
    VoxelGridPtr redistance_grid(const VoxelGrid& vgrid, float iso, float exterior_range, float interior_range)
    {
        auto new_grid = openvdb::tools::levelSetRebuild(
            vgrid.grid, iso, exterior_range, interior_range);

        if (!new_grid)
            return {};

        auto ret = make_voxelgrid(std::move(*new_grid));
        ret->grid.insertMeta(*vgrid.grid.deepCopyMeta());
        return ret;
    }

    VoxelGridPtr dilate_grid(const VoxelGrid& vgrid,
        float            exteriorBandWidth,
        float            interiorBandWidth)
    {
        constexpr int DilateIterations = 1;

        openvdb::FloatGrid::Ptr new_grid;

        float scale = get_voxel_scale(vgrid);

        if (interiorBandWidth > 0.f)
            new_grid = openvdb::tools::dilateSdf(
                vgrid.grid, scale * interiorBandWidth, openvdb::tools::NN_FACE_EDGE,
                DilateIterations,
                openvdb::tools::FastSweepingDomain::SWEEP_LESS_THAN_ISOVALUE);

        auto& arg = new_grid ? *new_grid : vgrid.grid;

        if (exteriorBandWidth > 0.f)
            new_grid = openvdb::tools::dilateSdf(
                arg, scale * exteriorBandWidth, openvdb::tools::NN_FACE_EDGE,
                DilateIterations,
                openvdb::tools::FastSweepingDomain::SWEEP_GREATER_THAN_ISOVALUE);

        VoxelGridPtr ret;

        if (new_grid)
            ret = make_voxelgrid(std::move(*new_grid));
        else
            ret = make_voxelgrid(vgrid.grid);

        // Copies voxel_scale metadata, if it exists.
        ret->grid.insertMeta(*vgrid.grid.deepCopyMeta());

        return ret;
    }

    CMeshO grid_to_mesh(
        const VoxelGrid& vgrid,
        double isovalue = 0.0,
        double adaptivity = 0.0,
        bool relaxDisorientedTriangles = true)
    {
        openvdb::initialize();

        std::vector<openvdb::Vec3s> points;
        std::vector<openvdb::Vec3I> triangles;
        std::vector<openvdb::Vec4I> quads;

        openvdb::tools::volumeToMesh(
            vgrid.grid, points, triangles, quads,
            isovalue, adaptivity, relaxDisorientedTriangles);

        CMeshO ret;
        for (const auto& p : points) {
            vcg::tri::Allocator<CMeshO>::AddVertex(
                ret, Point3m(p.x(), p.y(), p.z()));
        }

        auto add_face = [&ret](int a, int b, int c) {
            const int count = static_cast<int>(ret.vert.size());
            if (a < 0 || b < 0 || c < 0 ||
                a >= count || b >= count || c >= count)
                return;

            vcg::tri::Allocator<CMeshO>::AddFace(
                ret, &ret.vert[a], &ret.vert[b], &ret.vert[c]);
            };
        for (const auto& tri : triangles)
            add_face(tri[2], tri[1], tri[0]);

        for (const auto& quad : quads) {
            add_face(quad[2], quad[1], quad[0]);
            add_face(quad[3], quad[2], quad[0]);
        }

        ret.updateBoxAndNormals();
        return ret;
    }

    InteriorPtr generate_interior(const VoxelGrid& vgrid, const HollowingConfig& hc)
    {
        const double voxelScale = get_voxel_scale(vgrid);
        if (!(voxelScale > 0.0) || !std::isfinite(voxelScale))
            return {};

        const double offset = hc.min_thickness;
        const double closingDistance = hc.closing_distance;

        const float interiorRange =
            1.1f * float(offset + closingDistance);
        float exteriorRange = float(1.0 / voxelScale);
        constexpr float narrowBand = 1.0f;

        auto gridptr = dilate_grid(vgrid, exteriorRange, interiorRange);
        if (!gridptr)
            return {};

        double isoSurface = closingDistance;

        if (closingDistance > kScalarTolerance) {
            gridptr = redistance_grid(
                *gridptr,
                float(-(offset + closingDistance)),
                narrowBand,
                narrowBand);

            if (!gridptr)
                return {};

            gridptr = dilate_grid(
                *gridptr,
                float(1.1 * std::ceil(isoSurface)),
                0.0f);

            if (!gridptr)
                return {};

            exteriorRange = float(isoSurface);
        }
        else {
            isoSurface = -offset;
        }

        InteriorPtr interior(new Interior{});
        interior->mesh = grid_to_mesh(*gridptr, isoSurface, 0.0);

        if (interior->mesh.face.empty())
            return {};

        interior->gridptr = std::move(gridptr);
        interior->iso_surface = isoSurface;
        interior->thickness = offset;
        interior->full_narrowb =
            (exteriorRange + narrowBand / float(voxelScale)) / 2.0;

        return interior;
    }

    constexpr float HoleStickOutLength = 1.f;
    constexpr float IsoAtZero = 0.f;

    InteriorPtr generate_interior(
        const CMeshO& mesh,
        const HollowingConfig& hc = {})
    {
        if (mesh.vert.empty() || mesh.face.empty())
            return {};

        const double meshVolume =
            std::max(Scalarm(0), its_volume(mesh));

        const Scalarm voxelScale =
            get_voxel_scale(meshVolume, hc);

        auto params = MeshToGridParams{}
            .voxel_scale(voxelScale)
            .exterior_bandwidth(3.0f)
            .interior_bandwidth(3.0f);

        auto grid = mesh_to_grid(mesh, params);
        if (!grid)
            return {};

        auto rebuilt = redistance_grid(
            *grid,
            0.0f,
            params.exterior_bandwidth(),
            params.interior_bandwidth());

        if (!rebuilt)
            return {};

        return generate_interior(*rebuilt, hc);
    }

    void hollow_model(const CMeshO& mesh)
    {
        Scalarm thickness = 1.0;
        Scalarm quality = 0.5;
        Scalarm closing_d = 2.0;
        HollowingConfig hc{ thickness, quality, closing_d };
        InteriorPtr interior = generate_interior(mesh, hc);
        if (!interior || interior->mesh.face.empty()) {
            std::cerr << "Hollowed interior is empty!\n";
            return;
        }

        CMeshO& inner_mesh = interior->mesh;

        // 将 original_mesh 和 inner_mesh 做布尔差集，得到最终中空网格。
    }

    int main()
    {
        const char* input_path = "D:/AppData/MyProject/MeshOffsetting/MeshOffsetting/model/8916_9cm_x1.obj";
        const char* output_path = "D:/AppData/MyProject/MeshOffsetting/MeshOffsetting/model/8916_9cm_x1.ply";
        CMeshO mesh;
        mesh.face.EnableWedgeNormal();
        int load_mask = 0;
        vcg::tri::io::ImporterOBJ<CMeshO>::Open(mesh, input_path, load_mask);
        CMeshO point_cloud;
        mesh.updateBoxAndNormals();

        Scalarm thickness = 1.0;
        Scalarm quality = 0.5;
        Scalarm closing_d = 2.0;
        HollowingConfig hc{ thickness, quality, closing_d };
        const auto start = std::chrono::steady_clock::now();
        InteriorPtr interior = generate_interior(mesh, hc);
        const auto end = std::chrono::steady_clock::now();

        const std::chrono::duration<double> elapsed = end - start;
        std::cout << "Hollowing time: " << elapsed.count() << " seconds\n";

        if (!interior || interior->mesh.face.empty()) {
            std::cerr << "Hollowed interior is empty\n";
            return 1;
        }

        vcg::tri::io::ExporterPLY<CMeshO>::Save(
            interior->mesh,
            output_path,
            vcg::tri::io::Mask::IOM_VERTCOLOR);
        return 0;
    }