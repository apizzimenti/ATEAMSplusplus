
################################################################################
## PROJECT METADATA ############################################################
################################################################################

cmake_minimum_required(VERSION 4.2)

project(ATEAMS++
	VERSION 1.1.0
	LANGUAGES C CXX
	DESCRIPTION "Algebraic topology-enabled algorithms for spin systems."
)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED True)
set(CMAKE_CXX_EXTENSIONS OFF)

################################################################################
## LOCAL BUILD CONFIG ##########################################################
################################################################################
set(TEST TRUE)				# Builds all the tests in `tests`.
set(PROFILE FALSE)			# Builds the profiling code in `performance`.
set(TIMING FALSE)			# Builds all the timing code in `performance`.


set(NOEXCEPT TRUE)
set(DEBUG FALSE)			# If TRUE, does *not* specify the `NDEBUG` macro.
set(DEBUGGER FALSE)			# Builds code for use with a debugger (e.g. ggdb).

set(LOG_MISSED_OPT TRUE)	# If TRUE, logs all (missed) optimizations to `logs/`.

include(cmake/build-config.cmake)

################################################################################
## GLOBAL DEPENDENCIES #########################################################
################################################################################

# Threading building blocks (tbb) is required to use standard library parallelism
# (and parallelism more generally on linux systems on intel hardware).
find_package(PkgConfig REQUIRED)
find_package(OpenMP REQUIRED)
find_library(TBB NAMES tbb lbb REQUIRED)
pkg_check_modules(FLINT REQUIRED IMPORTED_TARGET flint)

# Set the choice of memory allocator. In testing on meglTower, mimalloc does
# the best. ONLY ONE OF THESE CAN BE USED AT A TIME.
set(mimalloc TRUE)
set(jemalloc FALSE)
set(tcmalloc FALSE)

# Turn OpenMP on/off.
set(OpenMP TRUE)

# Turn BS::thread_pool native extensions on or off.
set(ThreadPoolNativeExtensions TRUE)


################################################################################
## MAIN LIBRARY BUILD ##########################################################
################################################################################

# Add library and sources.
add_library(ATEAMS++ INTERFACE)
include(cmake/library.cmake)
include(GNUInstallDirs)

target_sources(ATEAMS++
	PUBLIC
	FILE_SET HEADERS
	BASE_DIRS ${PROJECT_SOURCE_DIR}/include/ ${PROJECT_SOURCE_DIR}/src/
	FILES ${SOURCE_HEADERS} ${SOURCE_IMPLEMENTATIONS}
)

# Special rule for building locally on macOS and using gnu screen: when screen
# creates a subshell, it doesn't remember what @rpath means, so the load path
# for libATEAMS++.dylib is uninterpretable.
if(APPLE)
	set_target_properties(ATEAMS++ PROPERTIES INSTALL_NAME_DIR ${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR})
	pkg_check_modules(TBB REQUIRED IMPORTED_TARGET tbb)
	target_link_libraries(ATEAMS++ INTERFACE PkgConfig::TBB)
endif()

# Install dependencies.
include(cmake/dependencies.cmake)

# Install the library.
set_target_properties(ATEAMS++ PROPERTIES PUBLIC_HEADER include/ATEAMS++/ATEAMS++.h)

install(
	TARGETS ${PROJECT_NAME}
	LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
	PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
	FILE_SET HEADERS DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)

# Install the pkg-config file.
include(cmake/pkg-config.cmake)

install(
	FILES ${CMAKE_BINARY_DIR}/ATEAMS++.pc
	DESTINATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig
)


################################################################################
## TESTING  ####################################################################
################################################################################
set(TEST_MODELS TRUE)
set(TEST_COMPLEXES TRUE)
set(TEST_ARITHMETIC TRUE)
set(TEST_TOPOLOGY TRUE)
set(TEST_STATISTICS TRUE)
set(TEST_CONFIG TRUE)

include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/testing.cmake)


################################################################################
## PROFILING  ##################################################################
################################################################################
set(PROFILE_CONFIG FALSE)
set(PROFILE_SAMPLES FALSE)
set(PROFILE_MODELS TRUE)
set(PROFILE_ARITHMETIC FALSE)
set(PROFILE_TOPOLOGY FALSE)

include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/profiling.cmake)

################################################################################
## TIMING ######################################################################
################################################################################
set(TIMING_SAMPLES FALSE)
set(TIMING_MODELS FALSE)
set(TIMING_ARITHMETIC FALSE)
set(TIMING_TOPOLOGY TRUE)

include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/timing.cmake)


if (PROFILE_SAMPLES OR TIMING_SAMPLES)
	add_executable(performance.filtrations performance/config/filtrations.cpp)
	target_link_libraries(performance.filtrations PUBLIC ATEAMS++)
	target_include_directories(performance.filtrations PUBLIC performance)
endif()
