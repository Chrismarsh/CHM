

set(FILTER_SRCS
		filters/macdonald_undercatch.cpp
		filters/scale_wind_speed.cpp
		filters/goodison_undercatch.cpp
		filters/debias_lw.cpp
		CACHE INTERNAL "" FORCE
		)

set(MODULE_SRCS

		modules/interp_met/const_llra_ta.cpp
		modules/interp_met/Liston_monthly_llra_ta.cpp
		modules/interp_met/Kunkel_monthlyTd_rh.cpp
		modules/interp_met/Liston_wind.cpp
		modules/interp_met/iswr_from_obs.cpp
		modules/interp_met/iswr_from_nwp.cpp
		modules/interp_met/Dodson_NSA_ta.cpp
		modules/interp_met/p_from_obs.cpp
		modules/interp_met/kunkel_rh.cpp
		modules/interp_met/rh_from_obs.cpp
		modules/interp_met/Longwave_from_obs.cpp
		modules/interp_met/Longwave_from_obs.cpp
		modules/interp_met/Dist_tlapse.cpp
		modules/interp_met/rh_no_lapse.cpp
		modules/interp_met/t_no_lapse.cpp
		modules/interp_met/p_no_lapse.cpp
		modules/interp_met/p_lapse.cpp
		modules/interp_met/lw_no_lapse.cpp
		modules/interp_met/uniform_wind.cpp
		modules/interp_met/MS_wind.cpp
		modules/interp_met/WindNinja.cpp
		modules/interp_met/Winstral_parameters.cpp
		modules/interp_met/t_monthly_lapse.cpp
		modules/interp_met/Cullen_monthly_llra_ta.cpp

		modules/point_mode.cpp

        modules/iswr.cpp
		modules/fetchr.cpp
		modules/Marsh_shading_iswr.cpp
		modules/Sicart_ilwr.cpp
		modules/PenmanMonteith_evaporation.cpp
		modules/interp_met/Thornton_p.cpp
		modules/Walcek_cloud.cpp
		modules/Harder_precip_phase.cpp
		modules/Burridge_iswr.cpp
		modules/Iqbal_iswr.cpp
		modules/Richard_albedo.cpp
		modules/snowpack.cpp
		modules/Gray_inf.cpp
		modules/Simple_Canopy.cpp
		modules/scale_wind_vert.cpp
		modules/sub_grid.cpp
    	modules/snow_slide.cpp
        modules/snowslide_pde.cpp
		modules/threshold_p_phase.cpp
		modules/solar.cpp
		modules/fast_shadow.cpp
        modules/deform_mesh.cpp
		modules/crop_rotation.cpp
        modules/PBSM3D.cpp
		modules/snobal.cpp
		modules/fsm.cpp
		modules/crocus.cpp

		modules/testing/mpi_example.cpp


		CACHE INTERNAL "" FORCE )


set(CHM_SRCS
		#main.cpp needs to be added below so we can re use CHM_SRCS in the gtest build
		core.cpp
		global.cpp
		station.cpp
		metdata.cpp

		physics/Atmosphere.cpp
		physics/PhysFunc.cpp

		mesh/triangulation.cpp
        mesh/ugrid_writer.cpp
        mesh/vtk_writer.cpp

		interpolation/inv_dist.cpp
		interpolation/TPSpline.cpp
		interpolation/nearest.cpp

		timeseries/timestep.cpp
		timeseries/timeseries.cpp
		timeseries/daily.cpp
		timeseries/netcdf.cpp

		utility/regex_tokenizer.cpp
		utility/timer.cpp
		utility/jsonstrip.cpp
		utility/readjson.cpp
		utility/gis.cpp

		interpolation/interpolation.cpp
        math/coordinates.cpp

		CACHE INTERNAL "" FORCE)


set (HEADER_FILES
        mesh
        modules
		physics
        modules/interp_met
		modules/snobal
		modules/testing
		math
        libmaw
        interpolation
        timeseries
        utility
		filters
        ${CMAKE_CURRENT_SOURCE_DIR}
		${CMAKE_BINARY_DIR}/src # for clion generated files / out of source builds
		CACHE INTERNAL "" FORCE
		)



set(EXT_TARGETS
		${ARPACK_LIBRARY}
		Threads::Threads
		GDAL::GDAL
		GSL::GSL
		PROJ::PROJ
		CGAL::CGAL
		HDF5::HDF5

		MeteoIO::MeteoIO
		Trilinos::Trilinos
		Sparsehash::Sparsehash

		Func::Func

		NetCDF::NetCDF
		TBB::tbb
		ARMADILLO::ARMADILLO # needs to be upper case
		Eigen3::Eigen

		BLAS::BLAS

		VTK::CommonCore
		VTK::CommonDataModel
		VTK::CommonTransforms
		VTK::FiltersCore
		VTK::FiltersGeneral
		VTK::FiltersGeometry
		VTK::FiltersSources
		VTK::IOXML

		Boost::headers
		Boost::system
		Boost::filesystem
		Boost::date_time
		Boost::thread
		Boost::regex
		Boost::iostreams
		Boost::program_options

		spdlog::spdlog

		CACHE INTERNAL "" FORCE)

add_subdirectory(math)

if(USE_OMP)
	list( APPEND EXT_TARGETS OpenMP::OpenMP_CXX)
endif()

if(USE_OCL AND OPENCL_FOUND)
	list( APPEND EXT_TARGETS OpenCL::OpenCL)
endif()

if(${GPERFTOOLS}_FOUND)
	list( APPEND EXT_TARGETS Gperftools::Gperftools)
endif()

if(USE_JEMALLOC)
	list( APPEND EXT_TARGETS Jemalloc::Jemalloc)
endif()

if(MPI_FOUND AND USE_MPI)
	list( APPEND EXT_TARGETS MPI::MPI_CXX Boost::mpi)
endif()


if(BUILD_WITH_CONAN)
	# when we run make install all the RPATHs will be stripped out and set to these
	# n.b. $ORIGIN should have its dollar sign escaped with a backslash to have it end up with proper
	# syntax in the final executable.
	# https://gitlab.kitware.com/cmake/community/-/wikis/doc/cmake/RPATH-handling
	# !!!  these must be done before targets are defined in add_executable !!!!
	if (APPLE)
		set(CMAKE_INSTALL_RPATH "@executable_path/../lib")
	else()
		set(CMAKE_INSTALL_RPATH "\$ORIGIN/../lib")
	endif()
endif()


message("-- Final compile: ${CHM_BUILD_FLAGS}")

add_library(CHMmath OBJECT
  math/LinearAlgebra.cpp
  )

target_link_libraries(CHMmath
  ${EXT_TARGETS}
  )

target_include_directories(CHMmath PUBLIC
  ${HEADER_FILES}
)

set_target_properties(CHMmath
		PROPERTIES
		COMPILE_FLAGS ${CHM_BUILD_FLAGS})

# If OpenMP is disabled and the compiler supports it, explicitly disable
# OpenMP pragmas for this target to neutralize any inherited -fopenmp.
if(NOT USE_OMP AND CHM_HAS_FNO_OPENMP)
  target_compile_options(CHMmath PRIVATE -fno-openmp)
endif()


add_executable(
		CHM
		main.cpp # this needs to be here so we can reuse CHM_SRCS in the gtest build. but since it links it's own main, we cannot have this one.
		${CHM_SRCS}
		${FILTER_SRCS}
		${MODULE_SRCS}
)


# target_include_directories(CHM PRIVATE ${MPI_CXX_INCLUDE_PATH} ${HEADER_FILES} ${THIRD_PARTY_INCL_PATHS} )
target_include_directories(CHM PRIVATE ${HEADER_FILES} )
if(MPI_FOUND AND USE_MPI)
  target_include_directories(CHM PRIVATE ${MPI_CXX_INCLUDE_PATH} )
  target_compile_options(CHM PRIVATE ${MPI_CXX_COMPILE_FLAGS})
endif()



target_compile_features(CHM PRIVATE cxx_std_20)
target_link_libraries(
		CHM
		CHMmath
		chm_cvode
		${EXT_TARGETS}
		${THIRD_PARTY_TARGETS}
		${THIRD_PARTY_TARGETS}
)
set_target_properties(CHM
		PROPERTIES
		RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin"
		COMPILE_FLAGS ${CHM_BUILD_FLAGS}
		UNITY_BUILD OFF
		UNITY_BUILD_BATCH_SIZE 2
		)

# Explicitly disable OpenMP on CHM if requested and supported.
if(NOT USE_OMP AND CHM_HAS_FNO_OPENMP)
  target_compile_options(CHM PRIVATE -fno-openmp)
endif()

if(BUILD_WITH_CONAN)
	# the patches suggested by conan https://docs.conan.io/en/latest/howtos/manage_shared_libraries/rpaths.html
	# don't work for the gdal target (despite working elsewhere) for some reason. So, the strategy here is:
	# 1) The gdal libraries are patched at the conan package stage to fix the rpath issue
	# 2) Patch the CHM binary to ensure that we are absolutely looking for @rpath/dylibs
	if(APPLE)
		add_custom_command(TARGET CHM POST_BUILD
				#patch CHM to look for @rpath/ for all dylibs that aren't looking for @rpath
				COMMAND bash -c "otool -l ${CMAKE_BINARY_DIR}/bin/CHM | grep name | grep -v segname |  grep -v sectname | grep -v @rpath  | awk '{print $2}' | grep -v '^/' | while read x; do install_name_tool -change $x @rpath/`echo $x | grep -Eo '[a-zA-Z0-9_\.-]+\.dylib'` ${CMAKE_BINARY_DIR}/bin/CHM; done"

				#patch all our lib to look in @rpath
				COMMAND bash -c "ls ${CMAKE_BINARY_DIR}/lib | while read f; do otool -l ${CMAKE_BINARY_DIR}/lib/$f | grep name | grep -v segname |  grep -v sectname | grep -v @rpath  | awk '{print $2}' | grep -v '^/' | while read x; do install_name_tool -change $x @rpath/`echo $x | grep -Eo '[a-zA-Z0-9_\.-]+\.dylib'` ${CMAKE_BINARY_DIR}/lib/$f; done; done"

	#			COMMAND bash -c "ls ${CMAKE_BINARY_DIR}/lib | while read f; do otool -l ${CMAKE_BINARY_DIR}/lib/$f | grep name | grep -v segname |  grep -v sectname | grep -v @rpath  | awk '{print $2}' | grep '/Users' | while read x; do install_name_tool -change $x `echo $x | grep -Eo '[a-zA-Z0-9_\.-]+\.dylib'` ${CMAKE_BINARY_DIR}/lib/$f; done; done"

				# These are likely no longer needed
					#patch netcdf-cxx to look for an @rpath
					#COMMAND bash -c "nccxx=`otool -l ${CMAKE_BINARY_DIR}/bin/CHM |grep libnetcdf-cxx | awk '{print $2}' | grep -Eo '[a-zA-Z0-9_+\.-]+\.dylib'`; nc=`otool -l ${CMAKE_BINARY_DIR}/bin/CHM |grep libnetcdf | grep -v cxx | awk '{print $2}' | grep -Eo '[a-zA-Z0-9_\.-]+\.dylib'`; install_name_tool -change $nc @rpath/$nc ${CMAKE_BINARY_DIR}/lib/$nccxx"

				#strip all LC_RPATH from our non-install binary
				COMMAND bash -c "otool -l ${CMAKE_BINARY_DIR}/bin/CHM | grep LC_RPATH -A2 | grep path | awk '{print $2}' | while read x; do install_name_tool -delete_rpath $x ${CMAKE_BINARY_DIR}/bin/CHM; done"

				#strip all LC_RPATH from our libs
				COMMAND bash -c "ls ${CMAKE_BINARY_DIR}/lib | while read f; do otool -l ${CMAKE_BINARY_DIR}/lib/$f | grep LC_RPATH -A2 | grep path | awk '{print $2}' | while read x; do install_name_tool -delete_rpath $x ${CMAKE_BINARY_DIR}/lib/$f; done; done"

				#update LC_RPATH for our non-install binary
				COMMAND bash -c "install_name_tool -add_rpath @executable_path/../lib ${CMAKE_BINARY_DIR}/bin/CHM"

	#			COMMAND bash -c "ls ${CMAKE_BINARY_DIR}/lib | while read f; do install_name_tool -add_rpath @executable_path ${CMAKE_BINARY_DIR}/lib/$f; done"

				VERBATIM
				)


	else()
		# General note for this whole section: it's important to note that RUNPATH has become the default for ld, superceeding RPATH
		# The search paths are RPATH -> LD_LIBRARY_PATH -> RUNPATH
		# However, RPATH resolves transient libraries (eg., netcdf-cxx requires netcdf-c) whereas RUNPATH does NOT
		# https://stackoverflow.com/a/55283740/410074
		# https://bugs.debian.org/cgi-bin/bugreport.cgi?bug=847298

		# So the approach here will be to use the old style dtags -Wl,--disable-new-dtags
		# ie., use RPATH instead of RUNPATH
		# and update the RPATH to be like our install path. Note RPATH is not used if RUNPATH is present.
		target_link_options(CHM
				PUBLIC "LINKER:--disable-new-dtags" )

		add_custom_command(TARGET CHM POST_BUILD
	#			# Some .so will have runpaths, some do not. Just remove them all. The RUNPATHS override the binarie's rpath (I don't know why)
				COMMAND bash -c "cd ${CMAKE_BINARY_DIR}/lib ; ls | while read x; do patchelf --remove-rpath $x; done"
	#
	#			# RPATH correctly works, so unlikely to be needed but kept just in case.
	#			# This removes all runpaths , and then here we will patch each .so to have the correct RUNPATH
				COMMAND bash -c "cd ${CMAKE_BINARY_DIR}/lib ; ls | while read x; do patchelf --set-rpath '\$ORIGIN/../lib' $x; done"
	#
	#			#see if there are any hard coded paths in your binary and if so replace with just the so name
	#			COMMAND  bash -c "readelf ${CMAKE_BINARY_DIR}/bin/CHM -d | grep NEEDED |awk '{print $5}' | grep '\\[/'  | awk -F'[\\[\\]]' '{print $2}' | while read x; do patchelf --replace-needed $x `echo $x | grep -Eo '[a-zA-Z0-9_+\\.-]+so.*?'` ${CMAKE_BINARY_DIR}/bin/CHM; done"
	#
				VERBATIM
				)

	endif()
endif()

### Targets for the preprocessing tools
add_executable(
		partition
		preprocessing/partition/main.cpp
		preprocessing/partition/convert_mesh.cpp
		preprocessing/partition/partition_mesh.cpp
		preprocessing/partition/partition_output.cpp
		preprocessing/partition/partition_vtu.cpp
		${CHM_SRCS}
)
target_compile_features(partition PRIVATE cxx_std_20)


target_link_libraries(
		partition
		CHMmath
		${EXT_TARGETS}
		${THIRD_PARTY_TARGETS}
)
set_target_properties(partition
		PROPERTIES
		RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin"
		COMPILE_FLAGS ${CHM_BUILD_FLAGS}
		)

# Explicitly disable OpenMP on partition tool if requested and supported.
if(NOT USE_OMP AND CHM_HAS_FNO_OPENMP)
  target_compile_options(partition PRIVATE -fno-openmp)
endif()

if(BUILD_WITH_CONAN)
	if(APPLE)
		add_custom_command(TARGET partition POST_BUILD
				#patch CHM to look for @rpath/ for all dylibs that aren't looking for @rpath
				COMMAND bash -c "otool -l ${CMAKE_BINARY_DIR}/bin/partition | grep name | grep -v segname |  grep -v sectname | grep -v @rpath  | awk '{print $2}' | grep -v '^/' | while read x; do install_name_tool -change $x @rpath/`echo $x | grep -Eo '[a-zA-Z0-9_\.-]+\.dylib'` ${CMAKE_BINARY_DIR}/bin/partition; done"
				#strip all LC_RPATH from our non-install binary
				COMMAND bash -c "otool -l ${CMAKE_BINARY_DIR}/bin/partition | grep LC_RPATH -A2 | grep path | awk '{print $2}' | while read x; do install_name_tool -delete_rpath $x ${CMAKE_BINARY_DIR}/bin/partition; done"
				#update LC_RPATH for our non-install binary
				COMMAND bash -c "install_name_tool -add_rpath @executable_path/../lib ${CMAKE_BINARY_DIR}/bin/partition"
				VERBATIM)
	else()
		# same as CHM build
		target_link_options(partition
				PUBLIC "LINKER:--disable-new-dtags" )

		add_custom_command(TARGET partition POST_BUILD
				#			# Some .so will have runpaths, some do not. Just remove them all. The RUNPATHS override the binarie's rpath (I don't know why)
				COMMAND bash -c "cd ${CMAKE_BINARY_DIR}/lib ; ls | while read x; do patchelf --remove-rpath $x; done"
				#
				#			# RPATH correctly works, so unlikely to be needed but kept just in case.
				#			# This removes all runpaths , and then here we will patch each .so to have the correct RUNPATH
				COMMAND bash -c "cd ${CMAKE_BINARY_DIR}/lib ; ls | while read x; do patchelf --set-rpath '\$ORIGIN/../lib' $x; done"
				#
				#			#see if there are any hard coded paths in your binary and if so replace with just the so name
				#			COMMAND  bash -c "readelf ${CMAKE_BINARY_DIR}/bin/CHM -d | grep NEEDED |awk '{print $5}' | grep '\\[/'  | awk -F'[\\[\\]]' '{print $2}' | while read x; do patchelf --replace-needed $x `echo $x | grep -Eo '[a-zA-Z0-9_+\\.-]+so.*?'` ${CMAKE_BINARY_DIR}/bin/CHM; done"
				#
				VERBATIM
				)

	endif()
endif()

#make install will correctly set the rpath for us to find the lib/ dir with the so/dylibs we need
install(TARGETS CHM RUNTIME)
install(TARGETS partition RUNTIME)

if(BUILD_WITH_CONAN)
	install(DIRECTORY ${CMAKE_BINARY_DIR}/lib/
			DESTINATION ${CMAKE_INSTALL_PREFIX}/lib)
endif()

if(STATIC_ANLAYSIS)
	include( ${CMAKE_SOURCE_DIR}/CMake/PVS-Studio.cmake)
	pvs_studio_add_target(TARGET analyze ALL
			OUTPUT FORMAT errorfile
			ANALYZE CHM
			LICENSE "/home/chris/Downloads/PVS-Studio.lic"
			LOG CHM.plog
			)
endif()

if (BUILD_TESTS)
	message(STATUS "Tests enabled. Run with make check")

    find_package(Python3 QUIET COMPONENTS Interpreter)
    if(Python3_Interpreter_FOUND AND MPI_FOUND AND USE_MPI)
        add_test(NAME partition_hdf5
                 COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/functional_tests/mesh_versioning/test_partition.py
                         $<TARGET_FILE:partition> --mpiexec ${MPIEXEC_EXECUTABLE})
        set_tests_properties(partition_hdf5 PROPERTIES SKIP_RETURN_CODE 77 PROCESSORS 3)
    endif()

	set(TEST_SRCS
			tests/test_station.cpp
			tests/test_snowslide_pde.cpp
			tests/test_snowslide_regions.cpp
			tests/test_snowpack_transport.cpp
			tests/test_interpolation.cpp
			tests/test_timeseries.cpp
			tests/test_core.cpp
			tests/test_variablestorage.cpp
			tests/test_metdata.cpp
			tests/test_netcdf.cpp
			#    test_mesh.cpp
			tests/test_regexptokenizer.cpp
			#    test_daily.cpp
            tests/test_triangulation.cpp
            tests/test_crocus.cpp
            tests/test_crocus_logging.cpp
			tests/main.cpp
    )

	set(GTEST_LINK
			GTest::gtest
			)

	add_executable(
			runUnitTests
			${CHM_SRCS}
			${FILTER_SRCS}
			${MODULE_SRCS}
			${TEST_SRCS}
	)
	set_target_properties(runUnitTests
			PROPERTIES
			COMPILE_FLAGS ${CHM_BUILD_FLAGS})

	target_include_directories(runUnitTests PRIVATE ${HEADER_FILES} )

	if(MPI_FOUND AND USE_MPI)
	  target_include_directories(runUnitTests PRIVATE ${MPI_CXX_INCLUDE_PATH} )
	  target_compile_options(runUnitTests PRIVATE ${MPI_CXX_COMPILE_FLAGS})
	endif()

	target_link_libraries(
			runUnitTests
			CHMmath
			chm_cvode
			${EXT_TARGETS}
			${GTEST_LINK}
			${THIRD_PARTY_TARGETS}
	)

	set_target_properties(runUnitTests
			PROPERTIES
			RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/tests"
			)

	add_test(NAME crocus_checkpoint COMMAND runUnitTests --gtest_filter=Crocus.*)
	add_test(NAME snowpack_transport COMMAND runUnitTests --gtest_filter=SnowpackTransport.*)

	# Explicitly disable OpenMP on unit tests if requested and supported.
	if(NOT USE_OMP AND CHM_HAS_FNO_OPENMP)
	  target_compile_options(runUnitTests PRIVATE -fno-openmp)
	endif()

    if(NOT MPIEXEC_MAX_NUMPROCS OR MPIEXEC_MAX_NUMPROCS GREATER_EQUAL 2)
        add_test(NAME core_module_failure
            COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
                    $<TARGET_FILE:runUnitTests> ${MPIEXEC_POSTFLAGS} --gtest_filter=CoreRun.*
            WORKING_DIRECTORY $<TARGET_FILE_DIR:runUnitTests>)
        set_tests_properties(core_module_failure PROPERTIES PROCESSORS 2 TIMEOUT 60)
    endif()

    foreach(ranks RANGE 1 3)
        if(NOT MPIEXEC_MAX_NUMPROCS OR ranks LESS_EQUAL MPIEXEC_MAX_NUMPROCS)
            add_test(NAME snowslide_pde_mpi_${ranks}
                COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
                        $<TARGET_FILE:runUnitTests> ${MPIEXEC_POSTFLAGS}
                        --gtest_filter=SnowSlidePhysics.*:SnowSlideEvent.*:Boundary/SnowSlideFan.*:SnowSlideHalo.*)
            set_tests_properties(snowslide_pde_mpi_${ranks} PROPERTIES PROCESSORS ${ranks})
        endif()
    endforeach()

	#add the `make check` target that runs the unit tests
	set(TEST_DIR ${CMAKE_BINARY_DIR}/tests)
	add_custom_target(check COMMAND ${TEST_DIR}/runUnitTests
						DEPENDS runUnitTests
						WORKING_DIRECTORY ${TEST_DIR})


	#copy the data files from test_data to the dir that holds the test binary
	add_custom_command(TARGET runUnitTests PRE_BUILD
			COMMAND ${CMAKE_COMMAND} -E copy_directory
			${CMAKE_SOURCE_DIR}/test_data
			$<TARGET_FILE_DIR:runUnitTests>
			COMMENT "Copying files to $<TARGET_FILE_DIR:runUnitTests> from ${CMAKE_SOURCE_DIR}/test_data/")


endif()
