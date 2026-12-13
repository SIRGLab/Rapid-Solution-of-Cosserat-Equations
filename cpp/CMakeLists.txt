cmake_minimum_required(VERSION 3.16)
project(cosserat_observer CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
find_package(Threads REQUIRED)

add_library(cosserat src/rod.cpp src/solvers.cpp)
target_include_directories(cosserat PUBLIC include)

add_executable(cosserat_simulate src/simulate.cpp)
target_link_libraries(cosserat_simulate PRIVATE cosserat Threads::Threads)

add_executable(cosserat_tests tests/test_core.cpp)
target_link_libraries(cosserat_tests PRIVATE cosserat)
