cmake_minimum_required(VERSION 3.16)
project(env_test LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

find_package(Eigen3 REQUIRED)
find_package(OpenCV REQUIRED)
find_package(Ceres REQUIRED)

add_executable(env_test main.cpp)
target_include_directories(env_test PRIVATE ${OpenCV_INCLUDE_DIRS})
target_link_libraries(env_test PRIVATE
    Eigen3::Eigen
    ${OpenCV_LIBS}
    Ceres::ceres
)
