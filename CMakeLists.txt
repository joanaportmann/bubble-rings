project(TubeSystem)

include(CTest)
enable_testing()


# place binaries and libraries according to GNU standards


include(GNUInstallDirs)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/${CMAKE_INSTALL_LIBDIR})
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/${CMAKE_INSTALL_LIBDIR})
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/${CMAKE_INSTALL_BINDIR})

option(BUILD_TESTS "Build unit tests" ON)

if(BUILD_TESTS)
    include(cmake/googletest.cmake)
    fetch_googletest(
        ${PROJECT_SOURCE_DIR}/cmake
        ${PROJECT_BINARY_DIR}/googletest
        )
endif()


cmake_minimum_required(VERSION 3.9)

if(NOT WIN32)
    add_compile_options(-fno-omit-frame-pointer)
    add_compile_options(-fsanitize=address)
    add_compile_options(-lasan)

    # # What we want: LDFLAGS="-fsanitize=address"
    link_libraries("-fsanitize=address")
endif()

# set output paths
set(PROJECT_BINARY_DIR ${CMAKE_CURRENT_BINARY_DIR})
set(LIBRARY_OUTPUT_PATH ${PROJECT_BINARY_DIR})
set(EXECUTABLE_OUTPUT_PATH ${PROJECT_BINARY_DIR})

if(WIN32)
  MESSAGE("CMAKE_PREFIX_PATH: " $CMAKE_PREFIX_PATH)
  set(CMAKE_LIBRARY_PATH ${CMAKE_SOURCE_DIR}/src/ ${CMAKE_SOURCE_DIR}/lib/win7)
endif()

# default to Release builds
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "Release")
endif()

set (CMAKE_CXX_STANDARD 11)

# attempt to find the system's GLEW; build the included one if unsuccessful
find_package(GLEW QUIET)
if (GLEW_FOUND)
  MESSAGE("Using system GLEW")
  set(GLEW_INCLUDE_DIRS ${GLEW_INCLUDE_DIRS} ${GLEW_INCLUDE_DIRS}/GL) # At least on Ubuntu, system glew.h is actually in GL/
  link_libraries(${GLEW_LIBRARIES})
else()
  MESSAGE("System GLEW not found... falling back to local GLEW")
  add_subdirectory(lib/glew)
  set(GLEW_INCLUDE_DIRS ${CMAKE_SOURCE_DIR}/lib/glew)
  set(GLEW_LIBRARIES glew)
endif()

# Attempt to find the system's GLFW; build the included one if unsuccessful
find_package(glfw3 QUIET)
if (glfw3_FOUND)
  MESSAGE("Using system GLFW")
  # Note: target_link_libraries(glfw) performed in src/CMakeLists.txt should
  # actually bring in the necessary header files.
else()
  MESSAGE("System GLFW not found... falling back to local GLFW")
  include_directories(${CMAKE_SOURCE_DIR}/lib/glfw/include/)
  add_subdirectory(lib/glfw)
endif()

# add source directory to include path
include_directories(${CMAKE_SOURCE_DIR}/src/)
include_directories(${CMAKE_SOURCE_DIR}/test/)
include_directories(${CMAKE_SOURCE_DIR}/lib/lodePNG/)
#include_directories(${CMAKE_SOURCE_DIR}/lib/eigen-3.3.7)


# build source directory
add_subdirectory(lib/lodePNG)
#add_subdirectory(lib/eigen-3.3.7)
add_subdirectory(src)
if(BUILD_TESTS)
    add_subdirectory(test)
endif()

# documentation
find_package(Doxygen)
if(DOXYGEN_FOUND)
	# prepare doxygen configuration file
	configure_file(${CMAKE_CURRENT_SOURCE_DIR}/Doxyfile.in ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile)
	# add doc as target
	add_custom_target(doc ${DOXYGEN_EXECUTABLE} ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile)
endif(DOXYGEN_FOUND)


# google test

# include_directories(${CMAKE_SOURCE_DIR}/test/)


# Profiler gprof
if(NOT WIN32)
    SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -pg")
    SET(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -pg")
    SET(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} -pg")
endif()
