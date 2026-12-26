cmake_minimum_required(VERSION 3.16)
project(metro_cpp LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

include(CTest)
option(BUILD_ENV_TEST "Build the OpenCV, Eigen and Ceres environment check" ON)
if(BUILD_ENV_TEST)
    add_subdirectory(01_env_test)
endif()
add_subdirectory(02_non_ortho_calib)
