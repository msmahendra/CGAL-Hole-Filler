cmake_minimum_required(VERSION 3.20)

project(CGAL_HoleFiller_New)

find_package(CGAL CONFIG REQUIRED)
find_package(Eigen3 CONFIG REQUIRED)

add_executable(cgal_filler_new main.cpp)
add_executable(boundary_test boundary_test.cpp)

target_link_libraries(boundary_test PRIVATE
    CGAL::CGAL
    Eigen3::Eigen
)

target_compile_features(boundary_test PRIVATE cxx_std_17)

target_link_libraries(cgal_filler_new PRIVATE
    CGAL::CGAL
    Eigen3::Eigen
)

target_compile_features(cgal_filler_new PRIVATE cxx_std_17)
add_executable(polyline_test polyline_test.cpp)

target_link_libraries(polyline_test PRIVATE
    CGAL::CGAL
    Eigen3::Eigen
)

target_compile_features(polyline_test PRIVATE cxx_std_17)

add_executable(curved_patch_test curved_patch_test.cpp)

target_link_libraries(curved_patch_test PRIVATE
    CGAL::CGAL
    Eigen3::Eigen
)

target_compile_features(curved_patch_test PRIVATE cxx_std_17)