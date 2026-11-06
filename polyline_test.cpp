#include <CGAL/Simple_cartesian.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Polygon_mesh_processing/border.h>
#include <CGAL/Polygon_mesh_processing/triangulate_faces.h>
#include <CGAL/Polygon_mesh_processing/triangulate_hole.h>
#include <CGAL/boost/graph/IO/polygon_mesh_io.h>
#include <CGAL/utility.h>

#include <iostream>
#include <vector>
#include <iterator>
#include <cstddef>

namespace PMP = CGAL::Polygon_mesh_processing;

using Kernel = CGAL::Simple_cartesian<double>;
using Point = Kernel::Point_3;
using Mesh = CGAL::Surface_mesh<Point>;
using Halfedge = Mesh::Halfedge_index;
using Triangle = CGAL::Triple<std::size_t, std::size_t, std::size_t>;

int main(int argc, char** argv)
{
    if (argc < 3)
    {
        std::cout << "Usage: polyline_test input.obj output.txt\n";
        return 1;
    }

    Mesh mesh;

    if (!CGAL::IO::read_polygon_mesh(argv[1], mesh))
    {
        std::cout << "ERROR: Cannot read input mesh.\n";
        return 1;
    }

    PMP::triangulate_faces(mesh);

    std::vector<Halfedge> borders;

    for (Halfedge h : halfedges(mesh))
    {
        if (CGAL::is_border(h, mesh))
            borders.push_back(h);
    }

    std::cout << "Boundary edges found: "
              << borders.size() << "\n";

    std::vector<bool> visited(num_halfedges(mesh), false);

    int hole_number = 0;
    int filled = 0;

    for (Halfedge start : borders)
    {
        if (visited[start.idx()])
            continue;

        std::vector<Point> points;
        std::vector<Point> third_points;

        Halfedge h = start;

        do
        {
            visited[h.idx()] = true;

            points.push_back(mesh.point(source(h, mesh)));

            Halfedge inside = opposite(h, mesh);
            Halfedge next_inside = mesh.next(inside);

            third_points.push_back(
                mesh.point(target(next_inside, mesh))
            );

            h = mesh.next(h);

        } while (h != start && CGAL::is_border(h, mesh));

        ++hole_number;

        std::cout << "\nTesting hole " << hole_number
                  << " with " << points.size()
                  << " boundary points.\n";

        std::vector<Triangle> triangles;

        PMP::triangulate_hole_polyline(
            points,
            std::back_inserter(triangles)
        );

        if (!triangles.empty())
        {
            std::cout << "SUCCESS: Generated "
                      << triangles.size()
                      << " triangles.\n";
            ++filled;
        }
        else
        {
            std::cout << "FAILED: No triangulation found.\n";
        }
    }

    std::cout << "\nTested holes: " << hole_number
              << "\nSuccessful holes: " << filled << "\n";

    return 0;
}