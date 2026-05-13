cmake_minimum_required(VERSION 3.16)
project(GeodeticNetworkAdjustment LANGUAGES CXX)

set(CMAKE_BUILD_TYPE Debug)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(THIRDPARTY_DIR "D:/NoChinese/GICI_LIB/gcc_3rdparty")

include_directories(${THIRDPARTY_DIR}/eigen/local_install/include/eigen3)

set(Ceres_DIR ${THIRDPARTY_DIR}/ceres/local_install/lib/cmake/Ceres)
find_package(Ceres REQUIRED)

set(yaml-cpp_DIR ${THIRDPARTY_DIR}/yaml/build)
find_package(yaml-cpp REQUIRED)

include_directories(include)

set(SOURCES
    src/main.cpp
    src/point.cpp
    src/observation.cpp
    src/simulator.cpp
    src/adjuster.cpp
    src/utility.cpp
)

add_executable(${PROJECT_NAME} ${SOURCES})

target_link_libraries(${PROJECT_NAME}
    Ceres::ceres
    yaml-cpp
)