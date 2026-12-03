#include "CMeshO.h"
#include "Hollowing.h"
#include <wrap/io_trimesh/export_ply.h>
#include <wrap/io_trimesh/export_obj.h>
#include <wrap/io_trimesh/import_obj.h>
#include <vcg/complex/allocate.h>
#include <vcg/complex/algorithms/update/topology.h>
int main()
{
    const char* inputPath =
        "D:/AppData/MyProject/MeshOffsetting/MeshOffsetting/model/8916_9cm_x1.obj";
    const char* outputPath =
        "D:/AppData/MyProject/MeshOffsetting/MeshOffsetting/model/8916_9cm_x1_inner.obj";

    CMeshO mesh;
    mesh.face.EnableWedgeNormal();

    int loadMask = 0;
    const int loadResult = vcg::tri::io::ImporterOBJ<CMeshO>::Open(mesh, inputPath, loadMask);

    if (/*loadResult != 0 ||*/ mesh.vert.empty() || mesh.face.empty()) {
        std::cerr << "Failed to load a non-empty mesh\n";
        return 1;
    }

    vcg::tri::UpdateBounding<CMeshO>::Box(mesh);
    if (mesh.fn > 0) {
        vcg::tri::UpdateNormal<CMeshO>::PerFaceNormalized(mesh);
        vcg::tri::UpdateNormal<CMeshO>::PerVertexAngleWeighted(mesh);
    }
    //mesh.face.EnableWedgeNormal();
    mesh.face.EnableFFAdjacency();
    HollowingConfig hc;
    /*hc.min_thickness = 1.f;
    hc.quality = 0.5f;
    hc.closing_distance = 2.0f;*/
    hc.min_thickness = 0.1f;
    hc.quality = 0.0f;
    hc.closing_distance = 0.f;

    const auto start = std::chrono::steady_clock::now();
    InteriorPtr interior = generate_interior(mesh, hc);
    const auto end = std::chrono::steady_clock::now();

    const std::chrono::duration<double> elapsed = end - start;
    std::cout << "Hollowing time: "
        << elapsed.count() << " seconds\n";

    if (!interior || interior->mesh.face.empty()) {
        std::cerr << "Hollowed interior is empty\n";
        return 1;
    }

    /*const int saveResult = vcg::tri::io::ExporterPLY<CMeshO>::Save(
            interior->mesh,
            outputPath,
            vcg::tri::io::Mask::IOM_VERTCOLOR);*/
    const int saveResult = vcg::tri::io::ExporterOBJ<CMeshO>::Save(
        interior->mesh,
        outputPath,
        vcg::tri::io::Mask::IOM_VERTCOLOR);

    if (saveResult != 0) {
        std::cerr << "Failed to save the interior mesh\n";
        return 1;
    }

    return 0;
}