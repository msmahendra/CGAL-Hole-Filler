#include <iostream>
#include <fstream>
#include <string>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Polygon_mesh_processing/triangulate_hole.h>
#include <CGAL/Polygon_mesh_processing/border.h>
#include <CGAL/boost/graph/IO/OBJ.h>

typedef CGAL::Exact_predicates_inexact_constructions_kernel Kernel;
typedef CGAL::Surface_mesh<Kernel::Point_3> Mesh;
typedef boost::graph_traits<Mesh>::halfedge_descriptor halfedge_descriptor;

namespace PMP = CGAL::Polygon_mesh_processing;

int main(int argc, char* argv[]) {
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " input.obj output.obj" << std::endl;
        return 1;
    }

    std::string input_file = argv[1];
    std::string output_file = argv[2];

    Mesh mesh;
    if (!CGAL::IO::read_OBJ(input_file, mesh)) {
        std::cerr << "Failed to read input OBJ file." << std::endl;
        return 1;
    }

    std::vector<halfedge_descriptor> border_cycles;
    // CGAL 6.2 breaking change: moved from PMP:: namespace to global CGAL:: namespace
    PMP::extract_boundary_cycles(mesh, std::back_inserter(border_cycles));

    for (halfedge_descriptor h : border_cycles) {
        PMP::triangulate_refine_and_fair_hole(mesh, h, CGAL::parameters::all_default());
    }

    if (!CGAL::IO::write_OBJ(output_file, mesh)) {
        std::cerr << "Failed to write output OBJ file." << std::endl;
        return 1;
    }

    return 0;
}
