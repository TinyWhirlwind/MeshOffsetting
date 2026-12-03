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

# FindOpenVDB on Windows reports the import libraries without their DLL paths.
if(WIN32 AND OpenVDB_openvdb_LIBRARY AND Tbb_tbb_LIBRARY_RELEASE)
	get_filename_component(openvdb_lib_dir "${OpenVDB_openvdb_LIBRARY}" DIRECTORY)
	get_filename_component(tbb_lib_dir "${Tbb_tbb_LIBRARY_RELEASE}" DIRECTORY)
	set(openvdb_dll "${openvdb_lib_dir}/../bin/openvdb.dll")
	set(tbb_dll "${tbb_lib_dir}/../bin/tbb12.dll")
	if(EXISTS "${openvdb_dll}" AND EXISTS "${tbb_dll}")
		set(hollowing_runtime_dlls "${openvdb_dll}" "${tbb_dll}")
		if(Tbb_tbb_LIBRARY_DEBUG)
			get_filename_component(tbb_debug_lib_dir "${Tbb_tbb_LIBRARY_DEBUG}" DIRECTORY)
			set(tbb_debug_dll "${tbb_debug_lib_dir}/../bin/tbb12_debug.dll")
			if(EXISTS "${tbb_debug_dll}")
				list(APPEND hollowing_runtime_dlls "$<$<CONFIG:Debug>:${tbb_debug_dll}>")
			endif()
		endif()
		add_custom_command(TARGET Hollowing POST_BUILD
			COMMAND "${CMAKE_COMMAND}" -E copy_if_different
				${hollowing_runtime_dlls} "$<TARGET_FILE_DIR:Hollowing>"
			COMMAND_EXPAND_LISTS
			VERBATIM
		)
	endif()
endif()

if(MSVC)
	target_compile_options(Hollowing PRIVATE /bigobj)
endif()
if(OpenMP_CXX_FOUND)
	target_link_libraries(Hollowing PRIVATE OpenMP::OpenMP_CXX)
endif()
