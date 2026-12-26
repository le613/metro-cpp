cmake_minimum_required(VERSION 3.16)
project(non_ortho_calib LANGUAGES CXX)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    include(CTest)
endif()

find_package(Eigen3 REQUIRED)
find_package(Ceres REQUIRED)

add_library(calibration STATIC calibration.cpp)
target_compile_features(calibration PUBLIC cxx_std_17)
target_link_libraries(calibration PUBLIC Eigen3::Eigen Ceres::ceres)

add_executable(non_ortho_calib main.cpp)
target_link_libraries(non_ortho_calib PRIVATE calibration)

if(BUILD_TESTING)
    add_executable(model_test model_test.cpp)
    target_link_libraries(model_test PRIVATE calibration)
    add_test(NAME geometry COMMAND model_test)

    add_executable(calibration_test calibration_test.cpp)
    target_link_libraries(calibration_test PRIVATE calibration)
    foreach(case IN ITEMS noiseless held_out invalid_input)
        add_test(NAME ${case} COMMAND calibration_test ${case})
    endforeach()
endif()
