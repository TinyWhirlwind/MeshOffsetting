cmake_minimum_required(VERSION 3.24)

project(MeshOffsetting
	VERSION 0.1.0
	LANGUAGES CXX
)

include(FetchContent)

set(MESHOFFSET_SOURCES
	MeshOffsetting/main.cpp
	MeshOffsetting/src/SSVH.cpp
	MeshOffsetting/src/FCPWClosestPointQuery.cpp
	MeshOffsetting/src/IsosurfaceExtraction.cpp
	MeshOffsetting/src/DualContouring.cpp
	MeshOffsetting/src/SurfaceNets.cpp
	MeshOffsetting/src/Hollowing.cpp
	MeshOffsetting/src/CMeshO.cpp
	MeshOffsetting/src/UniformGrid.cpp
	MeshOffsetting/src/NarrowBandSDF.cpp
	MeshOffsetting/src/SlicerSDF.cpp
)

set(MESHOFFSET_HEADERS
	MeshOffsetting/include/SSVH.h
	MeshOffsetting/include/FCPWClosestPointQuery.h
	MeshOffsetting/include/IsosurfaceExtraction.h
	MeshOffsetting/include/IsosurfaceExtractionDetail.h
	MeshOffsetting/include/Hollowing.h
	MeshOffsetting/include/base_type.h
	MeshOffsetting/include/CMeshO.h
	MeshOffsetting/include/Tolerance.h
	MeshOffsetting/include/UniformGrid.h
	MeshOffsetting/include/NarrowBandSDF.h
	MeshOffsetting/include/SlicerSDF.h
	MeshOffsetting/include/GridEdgeTriangleIntersection.h
	MeshOffsetting/FCPW/FCPWPointTriangleDistance.h
)

add_executable(MeshOffset
	${MESHOFFSET_SOURCES}
	${MESHOFFSET_HEADERS}
)

source_group(
	TREE "${CMAKE_CURRENT_SOURCE_DIR}/MeshOffsetting"
	FILES
		${MESHOFFSET_SOURCES}
		${MESHOFFSET_HEADERS}
)

target_include_directories(MeshOffset
	PRIVATE
		"${CMAKE_CURRENT_SOURCE_DIR}/MeshOffsetting"
		"${CMAKE_CURRENT_SOURCE_DIR}/MeshOffsetting/include"
		"${CMAKE_CURRENT_SOURCE_DIR}/MeshOffsetting/FCPW"
		"${CMAKE_CURRENT_SOURCE_DIR}/Hollowing"
)

target_compile_features(MeshOffset PRIVATE cxx_std_20)
if(MSVC)
    target_compile_options(MeshOffset PRIVATE /bigobj)
endif()


target_compile_definitions(MeshOffset
	PRIVATE
		MESHLAB_SCALAR=float
)
set_property(SOURCE MeshOffsetting/main.cpp PROPERTY COMPILE_DEFINITIONS
	MESHOFFSET_MODEL_DIR="${CMAKE_CURRENT_SOURCE_DIR}/MeshOffsetting/model"
)

set(VCGLIB_ROOT
""
CACHE PATH
"VCGLib source directory or installation prefix"
)

find_path(VCGLIB_INCLUDE_DIR
	NAMES vcg/complex/complex.h

	HINTS
		"${VCGLIB_ROOT}"
		ENV VCGLIB_ROOT
		"D:/vcglib"
		"${CMAKE_CURRENT_SOURCE_DIR}/third_party/vcglib"
		
	PATH_SUFFIXES
	include
	
	DOC "Directory containing the vcg folder"
)

add_library(meshoffset_vcglib INTERFACE)

add_library(
	MeshOffsetting::VCGLib
	ALIAS meshoffset_vcglib
)

if(VCGLIB_INCLUDE_DIR)
	message(STATUS "Using local VCGLib: ${VCGLIB_INCLUDE_DIR}")
	set(VCGLIB_PLY_SOURCE "${VCGLIB_INCLUDE_DIR}/wrap/ply/plylib.cpp")
	
	target_include_directories(meshoffset_vcglib
		SYSTEM INTERFACE
		"${VCGLIB_INCLUDE_DIR}"
	)
	
	if(EXISTS "${VCGLIB_INCLUDE_DIR}/eigenlib/Eigen/Core")
		target_include_directories(meshoffset_vcglib
		SYSTEM INTERFACE
			"${VCGLIB_INCLUDE_DIR}/eigenlib"
		)
	else()
		find_package(Eigen3 CONFIG REQUIRED)
		target_link_libraries(meshoffset_vcglib
		INTERFACE Eigen3::Eigen
		)
endif()

else()
	message(STATUS "Local VCGLib not found; downloading it")
	
	set(VCG_HEADER_ONLY ON CACHE BOOL "" FORCE)
	set(VCG_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
	set(VCG_ALLOW_BUNDLED_EIGEN ON CACHE BOOL "" FORCE)
	FetchContent_Declare(
        vcglib

        GIT_REPOSITORY
            https://github.com/cnr-isti-vclab/vcglib.git

        GIT_TAG
            2025.07

        GIT_SHALLOW
            TRUE
    )

    FetchContent_MakeAvailable(vcglib)
	set(VCGLIB_PLY_SOURCE "${vcglib_SOURCE_DIR}/wrap/ply/plylib.cpp")

    target_link_libraries(meshoffset_vcglib
        INTERFACE vcglib
	)
endif()

set(FCPW_USE_ENOKI OFF CACHE BOOL "" FORCE)
set(FCPW_USE_EIGHT_WIDE_BRANCHING OFF CACHE BOOL "" FORCE)
set(FCPW_ENABLE_GPU_SUPPORT OFF CACHE BOOL "" FORCE)
set(FCPW_BUILD_BINDINGS OFF CACHE BOOL "" FORCE)
set(FCPW_BUILD_DEMO OFF CACHE BOOL "" FORCE)
set(FCPW_BUILD_TESTS OFF CACHE BOOL "" FORCE)

FetchContent_Declare(
	meshoffset_fcpw_dependency
	GIT_REPOSITORY https://github.com/rohan-sawhney/fcpw.git
	GIT_TAG v1.2.0
	GIT_SHALLOW TRUE
	GIT_SUBMODULES ""
	UPDATE_DISCONNECTED TRUE
)

FetchContent_MakeAvailable(meshoffset_fcpw_dependency)

target_sources(MeshOffset PRIVATE "${VCGLIB_PLY_SOURCE}")
source_group("Third Party" FILES "${VCGLIB_PLY_SOURCE}")

if(MSVC_CXX_ARCHITECTURE_ID STREQUAL "x64")
	find_program(MESHOFFSET_VCPKG_EXECUTABLE NAMES vcpkg
		HINTS "$ENV{VCPKG_ROOT}" "D:/vcpkg")
	set(mesh_offset_vcpkg_prefix "${CMAKE_BINARY_DIR}/vcpkg-installed/x64-windows")
	list(APPEND mesh_offset_vcpkg_prefixes "${mesh_offset_vcpkg_prefix}")
	if(MESHOFFSET_VCPKG_EXECUTABLE)
		get_filename_component(mesh_offset_vcpkg_root "${MESHOFFSET_VCPKG_EXECUTABLE}" DIRECTORY)
		list(APPEND mesh_offset_vcpkg_prefixes "${mesh_offset_vcpkg_root}/installed/x64-windows")
	endif()
	list(APPEND CMAKE_PREFIX_PATH ${mesh_offset_vcpkg_prefixes})
endif()

set(mesh_offset_local_deps
	"${CMAKE_CURRENT_SOURCE_DIR}/out/slice-deps"
	"${CMAKE_CURRENT_SOURCE_DIR}/build/slice-deps"
)
find_package(OpenVDB CONFIG QUIET PATHS ${mesh_offset_local_deps})
if(NOT TARGET OpenVDB::openvdb)
	if(MESHOFFSET_OPENVDB_MODULE_DIR AND
	   NOT EXISTS "${MESHOFFSET_OPENVDB_MODULE_DIR}/FindOpenVDB.cmake")
		unset(MESHOFFSET_OPENVDB_MODULE_DIR CACHE)
	endif()
	foreach(dependency_path IN ITEMS
		OpenVDB_INCLUDE_DIR OpenVDB_openvdb_INCLUDE_DIR OpenVDB_openvdb_LIBRARY
		Tbb_INCLUDE_DIR Tbb_tbb_LIBRARY_RELEASE Tbb_tbb_LIBRARY_DEBUG
	)
		if(${dependency_path} AND NOT EXISTS "${${dependency_path}}")
			unset(${dependency_path} CACHE)
		endif()
	endforeach()
	find_path(MESHOFFSET_OPENVDB_MODULE_DIR
		NAMES FindOpenVDB.cmake
		HINTS "${OpenVDB_ROOT}" ENV OpenVDB_ROOT
		PATHS ${mesh_offset_local_deps} ${mesh_offset_vcpkg_prefixes}
		PATH_SUFFIXES lib/cmake/OpenVDB lib64/cmake/OpenVDB share/openvdb
	)
	if(MESHOFFSET_OPENVDB_MODULE_DIR)
		list(PREPEND CMAKE_MODULE_PATH "${MESHOFFSET_OPENVDB_MODULE_DIR}")
		if(MESHOFFSET_OPENVDB_MODULE_DIR MATCHES "/share/openvdb$")
			get_filename_component(mesh_offset_openvdb_prefix
				"${MESHOFFSET_OPENVDB_MODULE_DIR}/../.." ABSOLUTE)
		else()
			get_filename_component(mesh_offset_openvdb_prefix
				"${MESHOFFSET_OPENVDB_MODULE_DIR}/../../.." ABSOLUTE)
		endif()
		list(PREPEND CMAKE_PREFIX_PATH "${mesh_offset_openvdb_prefix}")
		find_package(OpenVDB MODULE QUIET COMPONENTS openvdb)
	endif()
endif()

target_link_libraries(MeshOffset
	PRIVATE
		MeshOffsetting::VCGLib
		fcpw
)

# Windows Boost installations can put their package config under lib64-msvc-*.
if(Boost_INCLUDE_DIR AND NOT Boost_DIR)
	file(GLOB boost_config_dirs LIST_DIRECTORIES TRUE "${Boost_INCLUDE_DIR}/lib*/cmake/Boost-*")
	if(boost_config_dirs)
		find_package(Boost 1.74 CONFIG QUIET HINTS ${boost_config_dirs})
	endif()
endif()

set(CGAL_DISABLE_GMP ON)
find_package(CGAL 6.2 CONFIG QUIET
	HINTS "${CMAKE_CURRENT_SOURCE_DIR}/out/reconstruction-deps/CGAL-6.2.1")
if(CGAL_FOUND AND NOT TARGET TBB::tbb)
	find_package(TBB QUIET COMPONENTS tbb)
endif()
if(CGAL_FOUND AND TARGET TBB::tbb)
	add_library(meshoffset_cgal_dc STATIC MeshOffsetting/src/CGALReconstruction.cpp)
	target_compile_features(meshoffset_cgal_dc PRIVATE cxx_std_20)
	target_include_directories(meshoffset_cgal_dc PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/MeshOffsetting/include")
	target_compile_definitions(meshoffset_cgal_dc PRIVATE MESHLAB_SCALAR=float CGAL_LINKED_WITH_TBB NOMINMAX)
	target_link_libraries(meshoffset_cgal_dc PRIVATE CGAL::CGAL TBB::tbb MeshOffsetting::VCGLib)
	if(MSVC)
		target_compile_options(meshoffset_cgal_dc PRIVATE /bigobj)
	endif()
	target_compile_definitions(MeshOffset PRIVATE MESHOFFSET_HAS_CGAL_DC)
	target_link_libraries(MeshOffset PRIVATE meshoffset_cgal_dc)
elseif(CGAL_FOUND)
	message(STATUS "TBB not found; skipping the optional CGAL DC backend.")
else()
	message(STATUS "CGAL DC is unavailable. Set CGAL_DIR to CGAL 6.2 or newer to enable it.")
endif()

find_package(OpenMP QUIET)
if(WIN32 AND NOT MSVC)
	target_link_libraries(MeshOffset PRIVATE gdiplus)
endif()
if(OpenMP_CXX_FOUND)
	target_link_libraries(MeshOffset PRIVATE OpenMP::OpenMP_CXX)
endif()

function(meshoffset_copy_openvdb_runtime target)
	foreach(prefix IN LISTS mesh_offset_vcpkg_prefixes)
		if((OpenVDB_DIR STREQUAL "${prefix}/share/openvdb" OR
			MESHOFFSET_OPENVDB_MODULE_DIR STREQUAL "${prefix}/share/openvdb") AND
			EXISTS "${prefix}/bin/openvdb.dll")
			set(runtime_dir "$<IF:$<CONFIG:Debug>,${prefix}/debug/bin,${prefix}/bin>")
			add_custom_command(TARGET ${target} POST_BUILD
				COMMAND "${CMAKE_COMMAND}" -E copy_directory "${runtime_dir}" "$<TARGET_FILE_DIR:${target}>"
				VERBATIM)
			return()
		endif()
	endforeach()
	if(NOT WIN32 OR NOT OpenVDB_openvdb_LIBRARY OR NOT Tbb_tbb_LIBRARY_RELEASE)
		return()
	endif()
	get_filename_component(openvdb_lib_dir "${OpenVDB_openvdb_LIBRARY}" DIRECTORY)
	get_filename_component(tbb_lib_dir "${Tbb_tbb_LIBRARY_RELEASE}" DIRECTORY)
	set(openvdb_dll "${openvdb_lib_dir}/../bin/openvdb.dll")
	set(tbb_dll "${tbb_lib_dir}/../bin/tbb12.dll")
	if(EXISTS "${openvdb_dll}" AND EXISTS "${tbb_dll}")
		set(runtime_dlls "${openvdb_dll}" "${tbb_dll}")
		if(Tbb_tbb_LIBRARY_DEBUG)
			get_filename_component(tbb_debug_lib_dir "${Tbb_tbb_LIBRARY_DEBUG}" DIRECTORY)
			set(tbb_debug_dll "${tbb_debug_lib_dir}/../bin/tbb12_debug.dll")
			if(EXISTS "${tbb_debug_dll}")
				list(APPEND runtime_dlls "$<$<CONFIG:Debug>:${tbb_debug_dll}>")
			endif()
		endif()
		add_custom_command(TARGET ${target} POST_BUILD
			COMMAND "${CMAKE_COMMAND}" -E copy_if_different
				${runtime_dlls} "$<TARGET_FILE_DIR:${target}>"
			COMMAND_EXPAND_LISTS VERBATIM)
	endif()
endfunction()

add_subdirectory(Hollowing)
if(TARGET OpenVDB::openvdb)
	set_property(DIRECTORY PROPERTY VS_STARTUP_PROJECT Hollowing)
else()
	message(STATUS "Hollowing.exe requires OpenVDB. The Hollowing project is excluded from the default build.")
	set_property(DIRECTORY PROPERTY VS_STARTUP_PROJECT MeshOffset)
endif()
