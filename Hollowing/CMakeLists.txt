set(mesh_offsetting_dir "${PROJECT_SOURCE_DIR}/MeshOffsetting")
set(shared_mesh_source "${mesh_offsetting_dir}/src/CMeshO.cpp")

set(HOLLOWING_SOURCES main.cpp "${shared_mesh_source}")
set(HOLLOWING_HEADERS Hollowing.h Test/Test.h)

add_executable(Hollowing
	${HOLLOWING_SOURCES}
	${HOLLOWING_HEADERS}
)
source_group("Shared" FILES "${shared_mesh_source}")
source_group("Test" FILES Test/Test.h)

target_compile_features(Hollowing PRIVATE cxx_std_20)
target_include_directories(Hollowing PRIVATE
	"${CMAKE_CURRENT_SOURCE_DIR}"
	"${mesh_offsetting_dir}/include"
)
target_compile_definitions(Hollowing PRIVATE
	MESHLAB_SCALAR=float
	MESHOFFSET_MODEL_DIR="${mesh_offsetting_dir}/model"
)
target_link_libraries(Hollowing PRIVATE MeshOffsetting::VCGLib OpenVDB::openvdb)

meshoffset_copy_openvdb_runtime(Hollowing)

if(MSVC)
	target_compile_options(Hollowing PRIVATE /bigobj)
endif()
if(OpenMP_CXX_FOUND)
	target_link_libraries(Hollowing PRIVATE OpenMP::OpenMP_CXX)
endif()
