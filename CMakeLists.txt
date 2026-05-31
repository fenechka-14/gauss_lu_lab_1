cmake_minimum_required(VERSION 4.2)
project(gauss_lu_lab)

set(CMAKE_CXX_STANDARD 11)
#основная прога
add_executable(gauss_lu_lab source/main.cpp
        headers/matrix.h
        headers/solver.h
        source/matrix.cpp
        source/solver.cpp
        headers/DynamicArray.h
        headers/DynamicArray.tpp
)
#тесты