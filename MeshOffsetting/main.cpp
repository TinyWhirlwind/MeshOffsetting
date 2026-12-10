#include "CMeshO.h"
#include "Hollowing.h"
#include <wrap/io_trimesh/export_ply.h>
#include <wrap/io_trimesh/export_obj.h>
#include <wrap/io_trimesh/import_stl.h>
#include <wrap/io_trimesh/import_obj.h>
#include <vcg/complex/algorithms/clean.h>
#include <vcg/complex/algorithms/stat.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <vector>
#include <omp.h>
using namespace meshoffsetting;
int main()
{
    //omp_set_num_threads(1);
    const char* input_path = "D:/AppData/MyProject/MeshOffsetting/MeshOffsetting/model/8916_9cm_x1.obj";
    const char* output_path = "D:/AppData/MyProject/MeshOffsetting/MeshOffsetting/model/8916_9cm_x1_output.obj";
    CMeshO mesh;
    mesh.face.EnableWedgeNormal();
    int load_mask = 0;
    //vcg::tri::io::ImporterSTL<CMeshO>::Open(mesh, input_path, load_mask);
    vcg::tri::io::ImporterOBJ<CMeshO>::Open(mesh, input_path, load_mask);
    CMeshO point_cloud;
    /*vcg::tri::Clean<CMeshO>::RemoveDuplicateVertex(mesh);
    vcg::tri::Clean<CMeshO>::RemoveUnreferencedVertex(mesh);
    vcg::tri::Allocator<CMeshO>::CompactEveryVector(mesh);*/
    mesh.updateBoxAndNormals();
    const Scalarm average_edge = vcg::tri::Stat<CMeshO>::ComputeFaceEdgeLengthAverage(mesh);
    /*mesh.face.EnableMark();
    vcg::tri::InitFaceIMark(mesh);
    std::vector<CFaceO*> intersectFaces;
    bool hasIntersection = vcg::tri::Clean<CMeshO>::SelfIntersections(mesh, intersectFaces);
    if (!hasIntersection)
    {
        std::cout << "No self-intersections found." << std::endl;
    }*/
    Scalarm offset_dis = -0.2;
    Scalarm layer_thickness = 0.02;
    int n_layer = std::ceil((mesh.bbox.max.Z() - mesh.bbox.min.Z()) / layer_thickness);
    Point3m width = mesh.bbox.max - mesh.bbox.min;
    auto start_time = std::chrono::steady_clock::now();
    constexpr double target_cells_across_offset = 1.5;
    constexpr double min_cells_per_average_edge = 1.5;
    constexpr double max_cells_per_mm = 8.0;
    const double max_axis = std::max({ width.X(), width.Y(), width.Z() });
    if (!(average_edge > 0) || !std::isfinite(average_edge) ||
        !(max_axis > 0) || !std::isfinite(max_axis) || !std::isfinite(offset_dis))
    {
        std::cerr << "Grid sampling requires a finite offset and positive mesh dimensions and edge length.\n";
        return 1;
    }

    const double offset_size = std::abs(static_cast<double>(offset_dis));
    const double target_cells_per_mm = offset_size > 0
        ? target_cells_across_offset / offset_size
        : max_cells_per_mm;
    const double min_cells_per_mm = std::min(min_cells_per_average_edge / average_edge, max_cells_per_mm);
    const double cells_per_mm = std::clamp(target_cells_per_mm, min_cells_per_mm, max_cells_per_mm);

    // UniformGrid expands both sides by |offset| and divides the longest side by count - 3.
    const double padded_max_axis = max_axis + 2 * offset_size;
    const double requested_cells = std::ceil(padded_max_axis * cells_per_mm);
    const double max_cells = std::floor(padded_max_axis * max_cells_per_mm);
    const double requested_node_count = std::min(requested_cells, max_cells) + 3;
    if (requested_node_count <= 3 || requested_node_count > std::numeric_limits<int>::max())
    {
        std::cerr << "Adaptive grid resolution is outside the supported range.\n";
        return 1;
    }
    const int grid_node_count = static_cast<int>(requested_node_count);
    const double average_cell_width = padded_max_axis / (grid_node_count - 3);
    std::cout << "average_edge_length_mm: " << average_edge << "\n";
    std::cout << "grid_cells_per_mm: " << 1.0 / average_cell_width << "\n";
    std::cout << "average_cell_width: " << average_cell_width << "\n";
    std::cout << "grid_node_count: " << grid_node_count << "\n";
    Hollowing::ExtractOffsetSurface(mesh, offset_dis, grid_node_count, point_cloud, IsosurfaceExtractionMethod::SurfaceNets);
    //std::vector<DualContouring::EdgeIntersection> result = dc.GetIntersections();
    auto end_time = std::chrono::steady_clock::now();
    std::chrono::duration<double> elapsed_time = end_time - start_time;
    std::cout << "SDF and slicing time: " << elapsed_time.count() << " seconds\n";
    /*for (int i =0;i< result.size();++i)
    {
        auto vt = vcg::tri::Allocator<CMeshO>::AddVertex(point_cloud, result[i].position);
        vt->C() = vcg::Color4b(255, 0, 0, 255);
    }*/
    /*point_cloud.face.EnableMark();
    vcg::tri::InitFaceIMark(point_cloud);

    std::vector<CMeshO::FacePointer> intersectedFaces;
    bool is_intersect = vcg::tri::Clean<CMeshO>::SelfIntersections(point_cloud, intersectedFaces);
    if (is_intersect)
    {
        std::cout << "output self-intersection" << std::endl;
    }*/
    vcg::tri::io::ExporterOBJ<CMeshO>::Save(point_cloud, output_path, vcg::tri::io::Mask::IOM_VERTCOLOR);

    return 0;
}
