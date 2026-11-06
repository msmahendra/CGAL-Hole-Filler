#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Polygon_mesh_processing/triangulate_faces.h>
#include <CGAL/Polygon_mesh_processing/triangulate_hole.h>
#include <CGAL/Polygon_mesh_processing/border.h>
#include <CGAL/boost/graph/IO/polygon_mesh_io.h>
#include <CGAL/boost/graph/helpers.h>

#include <iostream>
#include <vector>
#include <iterator>

namespace PMP = CGAL::Polygon_mesh_processing;

using Kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
using Mesh = CGAL::Surface_mesh<Kernel::Point_3>;

int main(int argc, char* argv[])
{
    if (argc < 3)
    {
        std::cerr << "Usage: curved_patch_test input.obj output.obj\n";
        return 1;
    }

    Mesh mesh;

    if (!CGAL::IO::read_polygon_mesh(argv[1], mesh))
    {
        std::cerr << "ERROR: Could not load input mesh.\n";
        return 2;
    }

    PMP::triangulate_faces(mesh);

    std::vector<Mesh::Halfedge_index> border_cycles;

    PMP::extract_boundary_cycles(
        mesh,
        std::back_inserter(border_cycles)
    );

    std::cout << "Boundary loops: "
              << border_cycles.size() << "\n";

    if (border_cycles.empty())
    {
        std::cerr << "ERROR: No boundary loops found.\n";
        return 3;
    }

    // Opening 1 is the first boundary loop.
    auto h = border_cycles[0];

    std::vector<Mesh::Face_index> patch_faces;
    std::vector<Mesh::Vertex_index> patch_vertices;

    std::cout << "Testing curved patch on Opening 1...\n";

    try
    {
        auto result = PMP::triangulate_refine_and_fair_hole(
            mesh,
            h,
            CGAL::parameters::face_output_iterator(
                std::back_inserter(patch_faces))
            .vertex_output_iterator(
                std::back_inserter(patch_vertices))
        );

        std::cout << "Patch faces: "
                  << patch_faces.size() << "\n";

        std::cout << "New vertices: "
                  << patch_vertices.size() << "\n";

        std::cout << "Fairing result: "
                  << std::get<0>(result) << "\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "PATCH ERROR: "
                  << e.what() << "\n";
        return 4;
    }

    if (patch_faces.empty())
    {
        std::cerr << "FAILED: No patch was generated.\n";
        return 5;
    }

    if (!CGAL::IO::write_polygon_mesh(
        argv[2],
        mesh,
        CGAL::parameters::stream_precision(17)))
    {
        std::cerr << "ERROR: Could not save output.\n";
        return 6;
    }

    std::cout << "SUCCESS: Curved patch test saved.\n";

    return 0;
}