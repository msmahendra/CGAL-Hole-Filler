#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/linear_least_squares_fitting_3.h>
#include <CGAL/Polygon_mesh_processing/triangulate_faces.h>
#include <CGAL/Polygon_mesh_processing/border.h>
#include <CGAL/boost/graph/IO/polygon_mesh_io.h>
#include <CGAL/boost/graph/helpers.h>

#include <iostream>
#include <vector>
#include <cmath>
#include <limits>

namespace PMP = CGAL::Polygon_mesh_processing;

using Kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
using Mesh = CGAL::Surface_mesh<Kernel::Point_3>;

int main(int argc, char* argv[])
{
    if (argc != 2)
    {
        std::cout << "Usage: boundary_test.exe input.obj\n";
        return 1;
    }

    Mesh mesh;

    if (!CGAL::IO::read_polygon_mesh(argv[1], mesh))
    {
        std::cout << "ERROR: Cannot read mesh.\n";
        return 2;
    }

    PMP::triangulate_faces(mesh);

    std::vector<Mesh::Halfedge_index> cycles;
    PMP::extract_boundary_cycles(
        mesh, std::back_inserter(cycles));

    std::cout << "BOUNDARY GEOMETRY REPORT\n";
    std::cout << "========================\n";
    std::cout << "Total loops: " << cycles.size() << "\n";

    int loop_number = 0;

    for (auto h : cycles)
    {
        ++loop_number;

        double min_x = std::numeric_limits<double>::max();
        double min_y = min_x, min_z = min_x;
        double max_x = -min_x, max_y = -min_x, max_z = -min_x;

        double perimeter = 0.0;
        int count = 0;

        auto current = h;

        do
        {
            auto p = mesh.point(source(current, mesh));

            double x = CGAL::to_double(p.x());
            double y = CGAL::to_double(p.y());
            double z = CGAL::to_double(p.z());

            min_x = std::min(min_x, x);
            min_y = std::min(min_y, y);
            min_z = std::min(min_z, z);

            max_x = std::max(max_x, x);
            max_y = std::max(max_y, y);
            max_z = std::max(max_z, z);

            auto next = mesh.point(target(current, mesh));

            double dx = CGAL::to_double(next.x()) - x;
            double dy = CGAL::to_double(next.y()) - y;
            double dz = CGAL::to_double(next.z()) - z;

            perimeter += std::sqrt(dx*dx + dy*dy + dz*dz);

            ++count;
            current = mesh.next(current);

        } while (current != h);

        std::cout << "\nLOOP " << loop_number << "\n";
        std::cout << "Boundary edges: " << count << "\n";
        std::cout << "Perimeter: " << perimeter << "\n";

        std::cout << "X size: " << max_x - min_x << "\n";
        std::cout << "Y size: " << max_y - min_y << "\n";
        std::cout << "Z size: " << max_z - min_z << "\n";

        std::cout << "Minimum: "
                  << min_x << ", " << min_y << ", " << min_z << "\n";

        std::cout << "Maximum: "
                  << max_x << ", " << max_y << ", " << max_z << "\n";
    }
std::cout << "\nBOUNDARY VERTEX CHECK\n";
std::cout << "=====================\n";

int loop_id = 0;

for (auto h : cycles)
{
    ++loop_id;

    if (loop_id > 2)
        continue;

    int suspicious = 0;
    int boundary_vertices = 0;

    auto current = h;

    do
    {
        auto v = target(current, mesh);

        int total_edges = 0;
        int boundary_edges = 0;

        for (auto e : halfedges_around_target(v, mesh))
        {
            ++total_edges;

            if (mesh.is_border(e))
                ++boundary_edges;
        }

        if (boundary_edges > 1 || total_edges < 3)
        {
            ++suspicious;

            auto p = mesh.point(v);

            std::cout << "Suspicious vertex: "
                << CGAL::to_double(p.x()) << ", "
                << CGAL::to_double(p.y()) << ", "
                << CGAL::to_double(p.z())
                << " | Total edges: " << total_edges
                << " | Boundary edges: " << boundary_edges
                << "\n";
        }

        if (boundary_edges > 0)
            ++boundary_vertices;

        current = mesh.next(current);

    } while (current != h);

    std::cout << "Loop " << loop_id
        << " boundary vertices: " << boundary_vertices << "\n";

    std::cout << "Loop " << loop_id
        << " suspicious vertices: " << suspicious << "\n";

    std::cout << "Loop " << loop_id
              << " suspicious vertices: "
              << suspicious << "\n";
}
std::cout << "\n--- OPENING 1 EDGE SHAPE TEST ---\n";

int opening_index = 0;

for (auto h : cycles)
{
    ++opening_index;

    if (opening_index != 1)
        continue;

    double min_length = (std::numeric_limits<double>::max)();
    double max_length = 0.0;
    double total_length = 0.0;

    int short_edges = 0;
    int edge_count = 0;
    int zero_length_edges = 0;
    int duplicate_position_edges = 0;
    std::vector<Mesh::Vertex_index> boundary_vertices;
    auto current = h;

    do
    {
        auto v1 = target(current, mesh);
        boundary_vertices.push_back(v1);
        auto v2 = target(mesh.next(current), mesh);

        auto p1 = mesh.point(v1);
        auto p2 = mesh.point(v2);

        double dx = CGAL::to_double(p2.x() - p1.x());
        double dy = CGAL::to_double(p2.y() - p1.y());
        double dz = CGAL::to_double(p2.z() - p1.z());

        double length = std::sqrt(dx * dx + dy * dy + dz * dz);

        if (p1 == p2)
            ++duplicate_position_edges;

        if (length < 0.000000000001) {
            ++zero_length_edges;

            std::cout << "\nZERO-LENGTH EDGE FOUND\n";
            std::cout << "DX: " << dx << " DY: " << dy << " DZ: " << dz << "\n";

            std::cout << "Vertex 1 index: " << v1.idx() << "\n";
            std::cout << "Vertex 2 index: " << v2.idx() << "\n";

            std::cout << "Vertex 1 position: "
                << p1.x() << ", " << p1.y() << ", " << p1.z() << "\n";

            std::cout << "Vertex 2 position: "
                << p2.x() << ", " << p2.y() << ", " << p2.z() << "\n";

            std::cout << "Vertex 1 faces: "
                << CGAL::degree(v1, mesh) << "\n";

            std::cout << "Vertex 2 faces: "
                << CGAL::degree(v2, mesh) << "\n";
            std::cout << "Vertex 1 incident faces: ";
            for (auto f : mesh.faces()) {
                auto h = mesh.halfedge(f);
                auto h1 = h;
                do {
                    if (mesh.target(h1) == v1 || mesh.source(h1) == v1) {
                        std::cout << f.idx() << " ";
                        break;
                    }
                    h1 = mesh.next(h1);
                } while (h1 != h);
            }
            std::cout << "\n";

            std::cout << "Vertex 2 incident faces: ";
            for (auto f : mesh.faces()) {
                auto h = mesh.halfedge(f);
                auto h1 = h;
                do {
                    if (mesh.target(h1) == v2 || mesh.source(h1) == v2) {
                        std::cout << f.idx() << " ";
                        break;
                    }
                    h1 = mesh.next(h1);
                } while (h1 != h);
            }
            std::cout << "\n";
            std::cout << "\n--- FACE VERTICES ---\n";

            std::cout << "\n--- DUPLICATE EDGE CHECK ---\n";

            auto duplicate_h = mesh.halfedge(v1, v2);

            std::cout << "Halfedge valid: " << (duplicate_h != Mesh::null_halfedge()) << "\n";

            if (duplicate_h != Mesh::null_halfedge()) {
                std::cout << "Face on halfedge: "
                    << mesh.face(duplicate_h).idx() << "\n";

                std::cout << "Face on opposite halfedge: "
                    << mesh.face(mesh.opposite(duplicate_h)).idx() << "\n";

                auto opposite_h = mesh.opposite(duplicate_h);
                auto next_h = mesh.next(duplicate_h);
                auto prev_h = mesh.prev(duplicate_h);

                std::cout << "Next boundary vertex: "
                    << mesh.target(next_h).idx() << "\n";

                std::cout << "Previous boundary vertex: "
                    << mesh.source(prev_h).idx() << "\n";
                std::cout << "\n--- NEARBY VERTEX POSITIONS ---\n";

                for (int id : {18, 19, 20, 21}) {
                    auto v = Mesh::Vertex_index(id);
                    auto p = mesh.point(v);

                    std::cout << "Vertex " << id << ": "
                        << p.x() << ", "
                        << p.y() << ", "
                        << p.z() << "\n";
                }

                std::cout << "Boundary edge source: "
                    << mesh.source(duplicate_h).idx() << "\n";

                std::cout << "Boundary edge target: "
                    << mesh.target(duplicate_h).idx() << "\n";

                std::cout << "Opposite edge source: "
                    << mesh.source(opposite_h).idx() << "\n";

                std::cout << "Opposite edge target: "
                    << mesh.target(opposite_h).idx() << "\n";
            }

            for (auto f : mesh.faces()) {
                if (f.idx() == 19 || f.idx() == 20) {
                    std::cout << "Face " << f.idx() << ": ";

                    auto h = mesh.halfedge(f);
                    auto h1 = h;

                    do {
                        auto v = mesh.target(h1);
                        auto p = mesh.point(v);

                        std::cout << v.idx() << " ("
                            << p.x() << ", "
                            << p.y() << ", "
                            << p.z() << ") ";

                        h1 = mesh.next(h1);

                    } while (h1 != h);

                    std::cout << "\n";
                }
            }
            std::cout << "\n--- FACES AROUND DUPLICATE VERTICES ---\n";

            for (auto f : mesh.faces()) {
                auto h = mesh.halfedge(f);
                auto h1 = h;

                bool found = false;

                do {
                    int id = mesh.target(h1).idx();

                    if (id == 18 || id == 19 || id == 20 || id == 21) {
                        found = true;
                    }

                    h1 = mesh.next(h1);

                } while (h1 != h);

                if (found) {
                    std::cout << "Face " << f.idx() << ": ";

                    h1 = h;

                    do {
                        std::cout << mesh.target(h1).idx() << " ";
                        h1 = mesh.next(h1);
                    } while (h1 != h);

                    std::cout << "\n";
                }
            }
            std::cout << "\n--- ALL FACES USING VERTEX 20 ---\n";

            for (auto f : mesh.faces()) {
                auto h = mesh.halfedge(f);
                auto h1 = h;

                do {
                    if (mesh.target(h1).idx() == 20) {
                        std::cout << "Face " << f.idx() << "\n";
                        break;
                    }

                    h1 = mesh.next(h1);

                } while (h1 != h);
            }
            auto vertex18 = Mesh::Vertex_index(18);
            auto vertex20 = Mesh::Vertex_index(20);

            std::cout << "Vertex 18 is boundary: "
                << mesh.is_border(vertex18) << "\n";

            std::cout << "Vertex 20 is boundary: "
                << mesh.is_border(vertex20) << "\n";
        }

        min_length = (std::min)(min_length, length);
        max_length = (std::max)(max_length, length);
        total_length += length;

        if (length < 0.0005)
            ++short_edges;

        ++edge_count;
        current = mesh.next(current);

    } while (current != h);
  
    std::cout << "Opening 1 edges: " << edge_count << "\n";
    std::cout << "Shortest edge: " << min_length << "\n";
    std::cout << "Longest edge: " << max_length << "\n";
    std::cout << "Average edge: " << total_length / edge_count << "\n";
    std::cout << "Very short edges: " << short_edges << "\n";
    std::cout << "Zero-length edges: " << zero_length_edges << "\n";
    std::cout << "Duplicate position edges: "
        << duplicate_position_edges << "\n";
}
std::cout << "\n--- PLANE DEVIATION TEST ---\n";

int opening = 0;

for (auto h : cycles)
{
    ++opening;

    if (opening > 2)
        continue;

    std::vector<Kernel::Point_3> points;
   
    auto current = h;

    do
    {
        auto v = target(current, mesh);
        points.push_back(mesh.point(v));

        current = mesh.next(current);

    } while (current != h);

    Kernel::Plane_3 plane;

    CGAL::linear_least_squares_fitting_3(
        points.begin(),
        points.end(),
        plane,
        CGAL::Dimension_tag<0>()
    );

    double max_deviation = 0.0;
    double total_deviation = 0.0;

    for (const auto& p : points)
    {
        double a = CGAL::to_double(plane.a());
        double b = CGAL::to_double(plane.b());
        double c = CGAL::to_double(plane.c());
        double d0 = CGAL::to_double(plane.d());

        double numerator = std::abs(
            a * CGAL::to_double(p.x()) +
            b * CGAL::to_double(p.y()) +
            c * CGAL::to_double(p.z()) +
            d0
        );

        double denominator = std::sqrt(a * a + b * b + c * c);

        double d = numerator / denominator;
        if (d > max_deviation)
            max_deviation = d;

        total_deviation += d;
    }

    std::cout << "\nOpening " << opening << "\n";
    std::cout << "Boundary points: " << points.size() << "\n";
    std::cout << "Maximum deviation: " << max_deviation << "\n";
    std::cout << "Average deviation: "
        << total_deviation / points.size() << "\n";
}

std::cout << "\nREPORT COMPLETE\n";
return 0;
}