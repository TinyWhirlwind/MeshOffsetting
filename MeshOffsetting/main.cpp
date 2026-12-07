#include "CMeshO.h"
#include "NarrowBandSDF.h"
#include "SurfaceReconstruction.h"
#include <wrap/io_trimesh/export_ply.h>
#include <wrap/io_trimesh/export_obj.h>
#include <wrap/io_trimesh/import_stl.h>
#include <wrap/io_trimesh/import_obj.h>
#include <vcg/complex/algorithms/clean.h>
#include <vcg/complex/algorithms/stat.h>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <omp.h>
using namespace meshoffsetting;
int main()
{
    //omp_set_num_threads(1);
    const char* input_path ="D:/AppData/MyProject/MeshOffsetting/MeshOffsetting/model/8916_9cm_x1.obj";
    const char* output_path ="D:/AppData/MyProject/MeshOffsetting/MeshOffsetting/model/8916_9cm_x1_output.obj";
    CMeshO mesh;
    mesh.face.EnableWedgeNormal();
    int load_mask = 0;
    //vcg::tri::io::ImporterSTL<CMeshO>::Open(mesh, input_path, load_mask);
    vcg::tri::io::ImporterOBJ<CMeshO>::Open(mesh, input_path, load_mask);
    CMeshO point_cloud;
#if 0
    NarrowBandSDF sdf(mesh, 0.,129,8);
    auto grid = sdf.GetGird();
    auto nodes = grid->GetNodes();
    for (int i = 0; i < nodes.size(); ++i)
    {
        Point3m pos = grid->NodePosition(i);
        if (nodes[i].state == GridNodeState::NodeDistanceReady)
        {
            auto vt = vcg::tri::Allocator<CMeshO>::AddVertex(point_cloud, pos);
            vt->C() = vcg::Color4b(255, 0, 0, 255);
        }
        else if(nodes[i].state != GridNodeState::Unknown)
        {
            //auto vt = vcg::tri::Allocator<CMeshO>::AddVertex(point_cloud, pos);
            //vt->C() = vcg::Color4b(0, 255, 0, 255);
        }
    }

#endif
    /*vcg::tri::Clean<CMeshO>::RemoveDuplicateVertex(mesh);
    vcg::tri::Clean<CMeshO>::RemoveUnreferencedVertex(mesh);
    vcg::tri::Allocator<CMeshO>::CompactEveryVector(mesh);*/
    mesh.updateBoxAndNormals();
    Scalarm average_edge = vcg::tri::Stat<CMeshO>::ComputeFaceEdgeLengthAverage(mesh);
    /*mesh.face.EnableMark();
    vcg::tri::InitFaceIMark(mesh);
    std::vector<CFaceO*> intersectFaces;
    bool hasIntersection = vcg::tri::Clean<CMeshO>::SelfIntersections(mesh, intersectFaces);
    if (!hasIntersection)
    {
        std::cout << "没有自相交" << std::endl;
    }*/
    Scalarm offset_dis = -0.2;
    Scalarm layer_thickness = 0.02;
    int n_layer = (mesh.bbox.max.Z() - mesh.bbox.min.Z())/ layer_thickness;
    Point3m width = mesh.bbox.max - mesh.bbox.min;
    auto start_time = std::chrono::steady_clock::now();
    //NarrowBandSDF sdf(mesh, offset_dis, 1000, 8);
    //SurfaceReconstruction::Reconstruct(sdf, ReconstructType::DC, point_cloud);
    static Scalarm MAX_OVERSAMPL = 8.0;
    static Scalarm MIN_SAMPLES_IN_WALL = 1.0;
    Scalarm max_axis = std::max({ width.X(), width.Y(), width.Z() });
    Scalarm appro_count = max_axis / average_edge + 1;
    Scalarm grid_node_count = std::max(appro_count, max_axis / std::abs(offset_dis) + 1);
    Scalarm average_cell_width = std::max(1 / (grid_node_count - 1), 1 / MAX_OVERSAMPL);
    average_cell_width = std::min(std::abs(offset_dis)/ MIN_SAMPLES_IN_WALL, average_cell_width);
    grid_node_count = (int)1 / average_cell_width * max_axis;
    std::cout << "average_cell_width: " << average_cell_width << "\n";
    std::cout << "grid_node_count: " << grid_node_count << "\n";
	static Scalarm interpolation_tolerance = average_cell_width * 0.5;
    SurfaceReconstruction::Reconstruct(mesh, offset_dis, grid_node_count, OffsetReconstructionMethod::OpenVDB, point_cloud);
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
    vcg::tri::io::ExporterOBJ<CMeshO>::Save(point_cloud, output_path, vcg::tri::io::Mask::IOM_VERTCOLOR);

    return 0;
}
