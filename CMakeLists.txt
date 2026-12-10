cmake_minimum_required(VERSION 3.16)
project(planet_orbit CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)       # timing results are only meaningful in Release
endif()

# Eigen is header-only. Pass its folder (the one that contains "Eigen/Dense"):
#   cmake -B build -DEIGEN3_INCLUDE_DIR="C:/path/to/eigen"
set(EIGEN3_INCLUDE_DIR "" CACHE PATH "Folder that contains Eigen/Dense")
if(NOT EXISTS "${EIGEN3_INCLUDE_DIR}/Eigen/Dense")
  message(FATAL_ERROR "Eigen not found. Set -DEIGEN3_INCLUDE_DIR=<folder containing Eigen/Dense>")
endif()

if(MSVC)
  add_compile_options(/utf-8 /W3)
  add_compile_definitions(_CRT_SECURE_NO_WARNINGS)   # plain fopen/fprintf, as in the lecture code
else()
  add_compile_options(-Wall -Wextra)
endif()

add_library(orbitcore STATIC src/kepler.cpp src/lsm.cpp src/data_io.cpp src/solar_system.cpp)
target_include_directories(orbitcore PUBLIC src "${EIGEN3_INCLUDE_DIR}")

foreach(app q1_orbit_fit q2_kepler3 q3_integrators q4_predict mars_planner orbit_sim)
  if(EXISTS "${CMAKE_SOURCE_DIR}/src/apps/${app}.cpp")
    add_executable(${app} src/apps/${app}.cpp)
    target_link_libraries(${app} orbitcore)
  endif()
endforeach()

add_executable(test_core tests/test_core.cpp)
target_link_libraries(test_core orbitcore)
