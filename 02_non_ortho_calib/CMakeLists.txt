cmake_minimum_required(VERSION 3.16)
project(non_ortho_calib LANGUAGES CXX)

find_package(Eigen3 REQUIRED)
find_package(Ceres REQUIRED)

add_executable(non_ortho_calib main.cpp)
target_link_libraries(non_ortho_calib PRIVATE
    Eigen3::Eigen
    Ceres::ceres
)
