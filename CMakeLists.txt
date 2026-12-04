cmake_minimum_required(VERSION 3.16)
project(MPMStudy LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_executable(mpm
    main.cpp
    src/Grid.cpp
    src/Material.cpp
    src/Solver.cpp
)
target_include_directories(mpm PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")

if(MSVC)
    target_compile_options(mpm PRIVATE /utf-8)
endif()
