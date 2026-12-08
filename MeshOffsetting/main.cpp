#include "CMeshO.h"
#include "NarrowBandSDF.h"
#include "SurfaceReconstruction.h"
#include <wrap/io_trimesh/export_ply.h>
#include <wrap/io_trimesh/export_obj.h>
#include <wrap/io_trimesh/import_stl.h>
#include <wrap/io_trimesh/import_obj.h>
#include <vcg/complex/algorithms/clean.h>
#include <vcg/complex/algorithms/stat.h>
#include <vcg/complex/algorithms/update/bounding.h>
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>
using namespace meshoffsetting;
namespace fs = std::filesystem;

static void ReconstructObj(const fs::path& input_path, const fs::path& output_path)
{
    using ObjImporter = vcg::tri::io::ImporterOBJ<CMeshO>;
    using ObjExporter = vcg::tri::io::ExporterOBJ<CMeshO>;
    const auto input_file = input_path.generic_string();
    const auto output_file = output_path.generic_string();
    CMeshO mesh;
    mesh.face.EnableWedgeNormal();
    int load_mask = 0;
    const int load_result = ObjImporter::Open(mesh, input_file.c_str(), load_mask);
    if (ObjImporter::ErrorCritical(load_result))
        throw std::runtime_error(ObjImporter::ErrorMsg(load_result));
    if (mesh.fn == 0)
        throw std::runtime_error("The OBJ contains no faces.");

    CMeshO point_cloud;
    /*vcg::tri::Clean<CMeshO>::RemoveDuplicateVertex(mesh);
    vcg::tri::Clean<CMeshO>::RemoveUnreferencedVertex(mesh);
    vcg::tri::Allocator<CMeshO>::CompactEveryVector(mesh);*/
    vcg::tri::UpdateBounding<CMeshO>::Box(mesh);
    const auto original_width = vcg::Point3d::Construct(mesh.bbox.max) - vcg::Point3d::Construct(mesh.bbox.min);
    const double shortest_axis = std::min({ original_width.X(), original_width.Y(), original_width.Z() });
    if (!(shortest_axis > 0) || !std::isfinite(shortest_axis))
        throw std::runtime_error("The shortest bounding-box axis must have a finite positive width.");

    const double scale = 1.0 / shortest_axis;
    for (auto& vertex : mesh.vert)
    {
        if (!vertex.IsD())
            vertex.P() = Point3m::Construct(vcg::Point3d::Construct(vertex.cP()) * scale);
    }
    mesh.updateBoxAndNormals();
    const Scalarm average_edge = vcg::tri::Stat<CMeshO>::ComputeFaceEdgeLengthAverage(mesh);

    mesh.face.EnableMark();
    vcg::tri::InitFaceIMark(mesh);
    std::vector<CFaceO*> intersectFaces;
    bool hasIntersection = vcg::tri::Clean<CMeshO>::SelfIntersections(mesh, intersectFaces);
    if (hasIntersection)
    {
        //std::cout << "No self-intersections found." << std::endl;
        return;
    }

    Scalarm offset_dis = -0.2;
    Point3m width = mesh.bbox.max - mesh.bbox.min;
    auto start_time = std::chrono::steady_clock::now();
    constexpr double min_cells_per_mm = 8.0;
    constexpr double cells_per_average_edge = 2.5;
    const double max_axis = std::max({ width.X(), width.Y(), width.Z() });
    if (!(average_edge > 0) || !std::isfinite(average_edge) ||
        !(max_axis > 0) || !std::isfinite(max_axis) || !std::isfinite(offset_dis))
    {
        throw std::runtime_error("Grid sampling requires a finite offset and positive mesh dimensions and edge length.");
    }

    const double cells_per_mm = std::max(min_cells_per_mm, cells_per_average_edge / average_edge);
    const double offset_size = std::abs(static_cast<double>(offset_dis));

    // UniformGrid expands both sides by |offset| and divides the longest side by count - 3.
    const double padded_max_axis = max_axis + 2 * offset_size;
    const double requested_node_count = std::ceil(padded_max_axis * cells_per_mm) + 3;
    if (requested_node_count > std::numeric_limits<int>::max())
    {
        throw std::runtime_error("Adaptive grid resolution exceeds the supported integer range.");
    }
    int grid_node_count = static_cast<int>(requested_node_count);
    const double average_cell_width = padded_max_axis / (grid_node_count - 3);
    /*std::cout << "average_edge_length_mm: " << average_edge << "\n";
    std::cout << "grid_cells_per_mm: " << 1.0 / average_cell_width << "\n";
    std::cout << "average_cell_width: " << average_cell_width << "\n";*/
    std::cout << input_path << "\n";
    //std::cout << "normalized_box_size: " << width.X() << ' ' << width.Y() << ' ' << width.Z() << "\n";
    std::cout << "grid_node_count: " << grid_node_count << "\n";
    grid_node_count = std::min(grid_node_count, 2000);
    SurfaceReconstruction::Reconstruct(mesh, offset_dis, grid_node_count, OffsetReconstructionMethod::PaperDC, point_cloud);
    //std::vector<DualContouring::EdgeIntersection> result = dc.GetIntersections();
    auto end_time = std::chrono::steady_clock::now();
    std::chrono::duration<double> elapsed_time = end_time - start_time;
    std::cout << "SDF and slicing time: "<< elapsed_time.count() << " seconds\n";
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
    const int save_result = ObjExporter::Save(point_cloud, output_file.c_str(), vcg::tri::io::Mask::IOM_VERTCOLOR);
    if (save_result != 0)
        throw std::runtime_error(ObjExporter::ErrorMsg(save_result));
}

int main()
{
    const fs::path model_dir = "D:/AppData/MyProject/MeshOffsetting/MeshOffsetting/model";
    const fs::path output_dir = model_dir / "output";
    try
    {
        std::vector<fs::path> input_paths;
        for (const auto& entry : fs::directory_iterator(model_dir))
        {
            if (!entry.is_regular_file())
                continue;

            auto extension = entry.path().extension().string();
            std::transform(extension.begin(), extension.end(), extension.begin(),
                [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
            if (extension == ".obj")
                input_paths.push_back(entry.path());
        }
        if (input_paths.empty())
            throw std::runtime_error("No OBJ files were found in the model directory.");

        std::sort(input_paths.begin(), input_paths.end());
        fs::create_directories(output_dir);
        std::size_t succeeded = 0;
        for (std::size_t i = 0; i < input_paths.size(); ++i)
        {
            const auto& input_path = input_paths[i];
            auto output_name = input_path.stem();
            output_name += "_output.obj";
            const auto output_path = output_dir / output_name;

            std::cout << '[' << i + 1 << '/' << input_paths.size() << "] "
                << input_path.filename().string() << std::endl;
            try
            {
                ReconstructObj(input_path, output_path);
                ++succeeded;
                std::cout << "Saved " << output_path.generic_string() << '\n';
            }
            catch (const std::exception& error)
            {
                std::cerr << "Failed " << input_path.filename().string() << " - " << error.what() << '\n';
            }
        }

        std::cout << "Succeeded " << succeeded << '/' << input_paths.size() << '\n';
        return succeeded == input_paths.size() ? 0 : 1;
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
