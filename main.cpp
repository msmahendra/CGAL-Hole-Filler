
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Polygon_mesh_processing/triangulate_hole.h>
#include <CGAL/Polygon_mesh_processing/triangulate_faces.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/boost/graph/border.h>
#include <CGAL/IO/polygon_mesh_io.h>
#include <CGAL/boost/graph/Euler_operations.h>
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/merge_border_vertices.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Polygon_mesh_processing/shape_predicates.h>
#include <CGAL/Polygon_mesh_processing/repair_degeneracies.h>
#include <CGAL/Polygon_mesh_processing/fair.h>
#include <CGAL/linear_least_squares_fitting_3.h>

#include <iostream>
#include <vector>
#include <string>
#include <iterator>
#include <tuple>
#include <exception>
#include <cmath>
#include <set>
#include <algorithm>
#include <map>
#include <queue>
#include <functional>

namespace PMP = CGAL::Polygon_mesh_processing;

using Kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
using Mesh = CGAL::Surface_mesh<Kernel::Point_3>;

int main(int argc, char* argv[])
{
    double adaptive_flat_strength = 0.85;
    if (argc < 3 || argc > 4)
    {
        std::cerr << "Usage: cgal_filler_new.exe input.obj output.obj [strength 0.0-1.0]\n";
        return 1;
    }

  

    if (argc == 4)
    {
        adaptive_flat_strength = std::stod(argv[3]);

        if (adaptive_flat_strength < 0.0 ||
            adaptive_flat_strength > 1.0)
        {
            std::cerr << "Strength must be between 0.0 and 1.0\n";
            return 1;
        }
    }
    std::cout << "Adaptive Flat strength: "
        << adaptive_flat_strength << "\n";
   

    const std::string input = "C:/CGAL_Project/test_output.obj";
    const std::string output = "C:/CGAL_Project/adaptive_flat_test.obj";

    Mesh mesh;

    std::cout << "Reading mesh...\n";

    if (!CGAL::IO::read_polygon_mesh(input, mesh) || mesh.is_empty())
    {
        std::cerr << "ERROR: Could not read mesh.\n";
        return 2;
    }
    std::cout << "Checking mesh for duplicate-position vertices...\n";

    std::size_t duplicate_count = 0;

    for (auto v1 : mesh.vertices())
    {
        for (auto v2 : mesh.vertices())
        {
            if (v1.idx() >= v2.idx())
                continue;

            if (mesh.point(v1) == mesh.point(v2))
            {
                ++duplicate_count;
                std::cout << "Duplicate vertices found: "
                    << v1.idx() << " and " << v2.idx() << "\n";
            }
        }
    }

    std::cout << "Duplicate-position pairs: "
        << duplicate_count << "\n";
    std::cout << "\n--- DUPLICATE VERTEX FACE CHECK ---\n";

    int check_vertices[] = {
        18, 20, 26714, 26715, 78271, 78272, 40592, 40770
    };

    for (int id : check_vertices)
    {
        auto v = Mesh::Vertex_index(id);

        std::cout << "\nVertex " << id << " faces: ";

        for (auto f : mesh.faces())
        {
            auto h = mesh.halfedge(f);
            auto h1 = h;

            do
            {
                if (mesh.target(h1) == v)
                {
                    std::cout << f.idx() << " ";
                    break;
                }

                h1 = mesh.next(h1);

            } while (h1 != h);
        }

        std::cout << "\n";
    }
    std::cout << "\n--- DUPLICATE REGION FACE GEOMETRY ---\n";

    int check_faces[] = {
        51396, 51397, 51398, 154743,
        78840, 79137
    };

    for (int id : check_faces)
    {
        for (auto f : mesh.faces())
        {
            if (f.idx() != id)
                continue;

            std::cout << "\nFace " << id << ": ";

            auto h = mesh.halfedge(f);
            auto h1 = h;

            do
            {
                auto v = mesh.target(h1);
                auto p = mesh.point(v);

                std::cout << v.idx() << " ("
                    << p.x() << ", "
                    << p.y() << ", "
                    << p.z() << ") ";

                h1 = mesh.next(h1);

            } while (h1 != h);

            std::cout << "\n";
            break;
        }
    }

    std::cout << "\n--- DEGENERATE FACE CONNECTIVITY ---\n";

    int test_faces[] = { 19, 20, 51396, 51397, 51398, 154743, 78840, 79137 };

    for (int id : test_faces)
    {
        for (auto f : mesh.faces())
        {
            if (f.idx() != id)
                continue;

            std::cout << "\nFace " << id << " adjacent faces: ";

            auto h = mesh.halfedge(f);
            auto h1 = h;

            do
            {
                auto opposite_h = mesh.opposite(h1);
                auto adjacent_f = mesh.face(opposite_h);

                if (adjacent_f != Mesh::null_face())
                    std::cout << adjacent_f.idx() << " ";
                else
                    std::cout << "[BOUNDARY] ";

                h1 = mesh.next(h1);

            } while (h1 != h);

            std::cout << "\n";
            break;
        }
    }
    std::cout << "\n--- COLLAPSED CLUSTER VERTEX CHECK ---\n";

    int test_vertices[] = { 26714, 26715, 78271, 78272 };

    for (int id : test_vertices)
    {
        auto v = Mesh::Vertex_index(id);

        std::cout << "\nVertex " << id << " connected vertices: ";

        for (auto h : CGAL::halfedges_around_target(v, mesh))
        {
            auto other = mesh.source(h);
            std::cout << other.idx() << " ";
        }

        std::cout << "\n";
    }
    std::cout << "\n--- TEST REPAIR: REMOVE COLLAPSED FACES ---\n";

    

    std::cout << "Triangulation successful.\n";

    std::cout << "Mesh loaded: "
              << num_vertices(mesh) << " vertices, "
              << num_faces(mesh) << " faces.\n";

    // Collect all original boundary cycles.
    // TEST ONLY: Work on a separate copy of the original mesh.
    Mesh test_mesh = mesh;

    std::cout << "\n--- COLLAPSED CLUSTER TEST ---\n";

    std::vector<Mesh::Face_index> collapsed_faces;

    int target_faces[] = { 51396, 51397, 51398, 154743 };

    for (int id : target_faces)
    {
        auto f = Mesh::Face_index(id);

        if (f != Mesh::null_face())
        {
            collapsed_faces.push_back(f);
        }
    }

    std::cout << "Collapsed faces identified: "
        << collapsed_faces.size() << "\n";
    std::size_t degenerate_count = 0;

    for (auto f : collapsed_faces)
    {
        auto h = test_mesh.halfedge(f);

        auto v1 = test_mesh.source(h);
        auto v2 = test_mesh.target(h);
        auto v3 = test_mesh.target(test_mesh.next(h));

        if (CGAL::collinear(
            test_mesh.point(v1),
            test_mesh.point(v2),
            test_mesh.point(v3)))
        {
            ++degenerate_count;
        }
    }

    std::cout << "Degenerate faces confirmed: "
        << degenerate_count << "\n";
    std::cout << "\nChecking collapsed face neighbors...\n";

    for (auto f : collapsed_faces)
    {
        std::cout << "Face " << f.idx() << ": ";

        auto h = test_mesh.halfedge(f);
        auto current = h;

        do
        {
            auto neighbor = test_mesh.face(test_mesh.opposite(current));

            if (neighbor == Mesh::null_face())
                std::cout << "BORDER ";
            else
                std::cout << neighbor.idx() << " ";

            current = test_mesh.next(current);

        } while (current != h);

        std::cout << "\n";
    }
    std::cout << "\n--- REMOVING COLLAPSED CLUSTER FROM TEST COPY ---\n";
    std::vector<std::size_t> component_ids(
        num_faces(test_mesh),
        0
    );

    auto fcm = get(CGAL::face_index, test_mesh);

    auto component_map = boost::make_iterator_property_map(
        component_ids.begin(),
        fcm
    );

    std::size_t component_count =
        PMP::connected_components(test_mesh, component_map);

    std::vector<std::size_t> component_sizes(component_count, 0);

    for (auto f : faces(test_mesh))
    {
        std::size_t id = get(component_map, f);
        component_sizes[id]++;
    }

    for (std::size_t i = 0; i < component_count; ++i)
    {
        std::cout << "Component " << i
            << " faces: " << component_sizes[i] << "\n";
    }

    std::cout << "Connected components before cleanup: "
        << component_count << "\n";
    std::size_t removed = PMP::keep_largest_connected_components(test_mesh, 1);
    std::cout << "Removed faces: "
        << test_mesh.number_of_removed_faces() << "\n";

    test_mesh.collect_garbage();

    std::cout << "\n--- MERGING DUPLICATE BOUNDARY VERTICES ---\n";

    PMP::merge_duplicated_vertices_in_boundary_cycles(test_mesh);

    std::cout << "\n--- REMOVING DEGENERATE FACES ---\n";

    std::size_t removed_degenerate =
        PMP::remove_degenerate_faces(test_mesh);

    std::cout << "Degenerate faces removed: "
        << removed_degenerate << "\n";

    std::cout << "Faces remaining: "
        << num_faces(test_mesh) << "\n";

    std::cout << "Mesh validity: "
        << CGAL::is_valid_polygon_mesh(test_mesh) << "\n";

    std::cout << "Vertex count after merging: "
        << num_vertices(test_mesh) << "\n";

    std::cout << "Duplicate boundary vertices processed.\n";
    std::cout << "Faces after garbage collection: "
        << num_faces(test_mesh) << "\n";

    std::cout << "Components removed: " << removed << "\n";
    std::cout << "Faces after cleanup: " << num_faces(test_mesh) << "\n";
    /*
    for (auto f : collapsed_faces)
    {
        if (test_mesh.is_valid(f))
        {
            CGAL::Euler::remove_face(
                test_mesh.halfedge(f),
                test_mesh
            );
        }
    }
    */

    std::cout << "Remaining faces in test copy: "
        << num_faces(test_mesh) << "\n";

    std::cout << "Test copy validity: "
        << CGAL::is_valid_polygon_mesh(test_mesh)
        << "\n";
    std::cout << "Test copy face count: "
        << num_faces(test_mesh) << "\n";

    std::cout << "Original test_mesh face count: "
        << num_faces(test_mesh) << "\n";

    std::vector<Mesh::Halfedge_index> border_cycles;

    CGAL::extract_boundary_cycles(
        test_mesh,
        std::back_inserter(border_cycles)
    );

    std::cout << "\nBoundary loops detected: "
              << border_cycles.size() << "\n";
    std::cout << "\n--- CHECKING DEGENERATE FACES ---\n";

    std::size_t degenerate_face_count = 0;

    for (auto f : faces(test_mesh))
    {
        if (PMP::is_degenerate_triangle_face(f, test_mesh))
        {
            ++degenerate_face_count;

            std::cout << "Degenerate face found: "
                << f.idx() << "\n";
        }
    }

    std::cout << "Total degenerate faces: "
        << degenerate_face_count << "\n";

    for (std::size_t i = 0; i < border_cycles.size(); ++i)
    {
        auto h = border_cycles[i];
        auto current = h;

        double min_length = 1e100;
        double max_length = 0.0;
        std::size_t zero_edges = 0;
        std::size_t edge_count = 0;

        do
        {
            auto v1 = source(current, test_mesh);
            auto v2 = target(current, test_mesh);

            double length = std::sqrt(
                CGAL::to_double(
                    CGAL::squared_distance(
                        test_mesh.point(v1),
                        test_mesh.point(v2)
                    )
                )
            );

            if (length < min_length)
                min_length = length;

            if (length > max_length)
                max_length = length;

            if (length < 1e-10)
            {
                ++zero_edges;

                

                auto p1 = test_mesh.point(v1);
                auto p2 = test_mesh.point(v2);

                std::cout << "ZERO EDGE FOUND:\n";
                std::cout << "Current loop index: " << i << "\n";
                std::cout << "Current edge index: " << edge(current, test_mesh).idx() << "\n";
                
                std::cout << "Vertex 1: " << v1.idx()
                    << " Position: "
                    << CGAL::to_double(p1.x()) << ", "
                    << CGAL::to_double(p1.y()) << ", "
                    << CGAL::to_double(p1.z()) << "\n";

                std::cout << "Vertex 2: " << v2.idx()
                    << " Position: "
                    << CGAL::to_double(p2.x()) << ", "
                    << CGAL::to_double(p2.y()) << ", "
                    << CGAL::to_double(p2.z()) << "\n";
                auto inside_face = face(opposite(current, test_mesh), test_mesh);

                std::cout << "Adjacent face index: "
                    << inside_face.idx() << "\n";

                std::cout << "Vertex 1 non-manifold: "
                    << PMP::is_non_manifold_vertex(v1, test_mesh) << "\n";

                std::cout << "Vertex 2 non-manifold: "
                    << PMP::is_non_manifold_vertex(v2, test_mesh) << "\n";

                std::cout << "Face vertices: ";

                for (auto fv : CGAL::vertices_around_face(
                    halfedge(inside_face, test_mesh), test_mesh))
                {
                    auto p = test_mesh.point(fv);

                    std::cout << "\nVertex " << fv.idx()
                        << ": "
                        << CGAL::to_double(p.x()) << ", "
                        << CGAL::to_double(p.y()) << ", "
                        << CGAL::to_double(p.z());
                }
                

                std::cout << "\n";

                std::cout << "All faces connected to these vertices:\n";

                for (auto f : faces(test_mesh))
                {
                    bool has_v1 = false;
                    bool has_v2 = false;

                    for (auto fv : CGAL::vertices_around_face(
                        halfedge(f, test_mesh), test_mesh))
                    {
                        if (fv == v1) has_v1 = true;
                        if (fv == v2) has_v2 = true;
                    }

                    if (has_v1 || has_v2)
                    {
                        std::cout << "Face " << f.idx()
                            << " contains Vertex 1: " << has_v1
                            << ", Vertex 2: " << has_v2 << "\n";
                    }
                }

              
            }
            auto current_edge = edge(current, test_mesh);

            if (PMP::is_degenerate_edge(current_edge, test_mesh))
            {
                std::cout << "CGAL FOUND DEGENERATE EDGE: "
                    << current_edge.idx() << "\n";
            }

            ++edge_count;
            current = next(current, test_mesh);

        } while (current != h && edge_count < 1000000);

        std::cout << "\nBoundary loop " << (i + 1) << "\n";
        std::cout << "Edges: " << edge_count << "\n";
        std::cout << "Shortest edge: " << min_length << "\n";
        std::cout << "Longest edge: " << max_length << "\n";
        std::cout << "Zero-length edges: " << zero_edges << "\n";
    }

    std::size_t filled = 0;
    std::size_t failed = 0;

    // Process each boundary independently.
    for (std::size_t i = 0; i < border_cycles.size(); ++i)
    {
        auto h = border_cycles[i];

        std::vector<Kernel::Point_3> boundary_points;

        std::set<Mesh::Vertex_index> boundary_vertex_set;

        auto current = h;

        do
        {
            auto v = target(current, test_mesh);

            boundary_points.push_back(test_mesh.point(v));

            // Remember original boundary vertices
            boundary_vertex_set.insert(v);

            current = next(current, test_mesh);

        } while (current != h);
        Kernel::Plane_3 best_fit_plane;

        CGAL::linear_least_squares_fitting_3(
            boundary_points.begin(),
            boundary_points.end(),
            best_fit_plane,
            CGAL::Dimension_tag<0>()
        );

        std::cout << "Best-fit plane calculated successfully."
            << std::endl;

        // Calculate the center of the hole boundary
        Kernel::Point_3 boundary_center(0, 0, 0);

        std::size_t boundary_vertex_count = 0;
        auto boundary_current = h;

        do
        {
            auto v = target(boundary_current, test_mesh);
            boundary_center = boundary_center +
                (test_mesh.point(v) - Kernel::Point_3(0, 0, 0));

            ++boundary_vertex_count;
            boundary_current = next(boundary_current, test_mesh);

        } while (boundary_current != h);

        boundary_center = CGAL::ORIGIN +
            ((boundary_center - CGAL::ORIGIN) /
                static_cast<double>(boundary_vertex_count));

        std::cout << "Boundary vertices: "
            << boundary_vertex_count << "\n";

        // Calculate average boundary radius
        double average_radius = 0.0;

        boundary_current = h;

        do
        {
            auto v = target(boundary_current, test_mesh);

            average_radius += std::sqrt(
                CGAL::to_double(
                    CGAL::squared_distance(
                        test_mesh.point(v),
                        boundary_center
                    )
                )
            );

            boundary_current = next(boundary_current, test_mesh);

        } while (boundary_current != h);

        average_radius /= static_cast<double>(boundary_vertex_count);

        std::cout << "Average boundary radius: "
            << average_radius << "\n";
        // Calculate maximum radius from the best-fit plane center
        double max_radius = 0.0;

        Kernel::Point_3 projected_center =
            best_fit_plane.projection(boundary_center);

        for (const auto& point : boundary_points)
        {
            Kernel::Point_3 projected_point =
                best_fit_plane.projection(point);

            double radius = std::sqrt(
                CGAL::to_double(
                    CGAL::squared_distance(
                        projected_point,
                        projected_center
                    )
                )
            );

            max_radius = (std::max)(max_radius, radius);
        }

        std::cout << "Maximum boundary radius: "
            << max_radius << "\n";

        if (!CGAL::is_border(h, test_mesh))
        {
            std::cout << "\nHole " << (i + 1)
                      << " is no longer a boundary. Skipping.\n";
            continue;
        }

        std::cout << "\n================================\n";
        std::cout << "Processing hole " << (i + 1)
                  << " of " << border_cycles.size() << "\n";

        std::vector<Mesh::Face_index> patch_faces;
        std::vector<Mesh::Vertex_index> patch_vertices;

        bool fairing_success = false;

        // First attempt: triangulation, refinement and fairing.
        try
        {
            auto result = PMP::triangulate_and_refine_hole(
                test_mesh,
                h,
                CGAL::parameters::face_output_iterator(
                    std::back_inserter(patch_faces))
                .vertex_output_iterator(
                    std::back_inserter(patch_vertices))
                .use_2d_constrained_delaunay_triangulation(false)
                .density_control_factor(0.75)
            );

            fairing_success = true;
            if (false && fairing_success && !patch_vertices.empty())
            {
                std::set<Mesh::Vertex_index> fair_region;

                // Include all newly created patch vertices
                for (auto v : patch_vertices)
                {
                    fair_region.insert(v);
                }

                // Include one ring of surrounding vertices
                for (auto v : patch_vertices)
                {
                    for (auto h : CGAL::halfedges_around_target(v, test_mesh))
                    {
                        fair_region.insert(source(h, test_mesh));
                    }
                }

                std::vector<Mesh::Vertex_index> fair_vertices(
                    fair_region.begin(), fair_region.end());

                bool expanded_fairing_success = PMP::fair(
                    test_mesh,
                    fair_vertices,
                    CGAL::parameters::fairing_continuity(1));

                std::cout << "Expanded fairing: "
                    << (expanded_fairing_success ? "SUCCESS" : "FAILED")
                    << std::endl;
            }

            std::cout << "Advanced patch faces: "
                      << patch_faces.size() << "\n";

            std::cout << "New patch vertices: "
                      << patch_vertices.size() << "\n";

            if (!patch_faces.empty())
            {
                ++filled;

                std::cout << "Hole filled using advanced method.\n";

                // Calculate weighted physical distance from each patch vertex
  // to the original boundary using Dijkstra's algorithm.

                std::set<Mesh::Vertex_index> patch_vertex_set(
                    patch_vertices.begin(), patch_vertices.end());

                std::map<Mesh::Vertex_index, double> boundary_distance;

                using DistanceEntry =
                    std::pair<double, Mesh::Vertex_index>;

                std::priority_queue<
                    DistanceEntry,
                    std::vector<DistanceEntry>,
                    std::greater<DistanceEntry>
                > distance_queue;

                // Initialize patch vertices directly connected to the original boundary
                for (auto v : patch_vertices)
                {
                    for (auto h : CGAL::halfedges_around_target(v, test_mesh))
                    {
                        auto neighbor = source(h, test_mesh);

                        if (boundary_vertex_set.find(neighbor) != boundary_vertex_set.end())
                        {
                            double edge_length = std::sqrt(
                                CGAL::to_double(
                                    CGAL::squared_distance(
                                        test_mesh.point(v),
                                        test_mesh.point(neighbor)
                                    )
                                )
                            );

                            if (boundary_distance.find(v) == boundary_distance.end() ||
                                edge_length < boundary_distance[v])
                            {
                                boundary_distance[v] = edge_length;
                                distance_queue.push({ edge_length, v });
                            }
                        }
                    }
                }
                // Calculate average distance of the first patch row from the boundary
                double seed_distance_sum = 0.0;
                std::size_t seed_distance_count = 0;

                for (const auto& entry : boundary_distance)
                {
                    seed_distance_sum += entry.second;
                    ++seed_distance_count;
                }

                double average_seed_distance = 0.0;

                if (seed_distance_count > 0)
                {
                    average_seed_distance =
                        seed_distance_sum / seed_distance_count;
                }

                double transition_start_distance = average_seed_distance;
                double transition_width = 8.0 * average_seed_distance;

                std::cout << "Average first-row distance: "
                    << average_seed_distance << "\n";

                std::cout << "Physical transition width: "
                    << transition_width << "\n";
                // Spread physical distances inward through the patch
                while (!distance_queue.empty())
                {
                    auto current_entry = distance_queue.top();
                    distance_queue.pop();

                    double current_distance = current_entry.first;
                    auto v = current_entry.second;

                    if (current_distance > boundary_distance[v])
                        continue;

                    for (auto h : CGAL::halfedges_around_target(v, test_mesh))
                    {
                        auto neighbor = source(h, test_mesh);

                        if (patch_vertex_set.find(neighbor) == patch_vertex_set.end())
                            continue;

                        double edge_length = std::sqrt(
                            CGAL::to_double(
                                CGAL::squared_distance(
                                    test_mesh.point(v),
                                    test_mesh.point(neighbor)
                                )
                            )
                        );

                        double new_distance = current_distance + edge_length;

                        if (boundary_distance.find(neighbor) == boundary_distance.end() ||
                            new_distance < boundary_distance[neighbor])
                        {
                            boundary_distance[neighbor] = new_distance;
                            distance_queue.push({ new_distance, neighbor });
                        }
                    }
                }

                std::cout << "Weighted boundary distance calculation: "
                    << boundary_distance.size() << " vertices\n";
                // Adaptive Flat: blend patch vertices toward the best-fit plane
                std::size_t adjusted_vertices = 0;
                double max_adjustment = 0.0;

                for (auto v : patch_vertices)
                {
                    Kernel::Point_3 original_point = test_mesh.point(v);

                    Kernel::Point_3 projected_point =
                        best_fit_plane.projection(original_point);

                    // Gradual flattening based on distance from the boundary
                    double distance = 0.0;

                    auto distance_it = boundary_distance.find(v);

                    if (distance_it != boundary_distance.end())
                    {
                        distance = distance_it->second;
                    }

                    double t =
                        (distance - transition_start_distance) / transition_width;
                    t = (std::max)(0.0, (std::min)(1.0, t));

                    double smooth_weight = t * t * (3.0 - 2.0 * t);
                   

                    double flatten_strength =
                        adaptive_flat_strength * smooth_weight;
                    // Protect original boundary vertices
                    if (boundary_vertex_set.find(v) != boundary_vertex_set.end())
                    {
                        continue;
                    }

                    
                    

                    Kernel::Point_3 adjusted_point =
                        original_point +
                        (projected_point - original_point) * flatten_strength;

                    double movement = std::sqrt(
                        CGAL::to_double(
                            CGAL::squared_distance(original_point, adjusted_point)
                        )
                    );

                    max_adjustment = (std::max)(max_adjustment, movement);
                    test_mesh.point(v) = adjusted_point;

                    ++adjusted_vertices;
                }

                std::cout << "Adaptive Flat adjusted vertices: "
                    << adjusted_vertices << "\n";

                std::cout << "Maximum Adaptive Flat movement: "
                    << max_adjustment << "\n";
                // Smooth the patch after Adaptive Flat
                if (!patch_vertices.empty())
                {
                    bool post_flat_fairing_success = PMP::fair(
                        test_mesh,
                        patch_vertices,
                        CGAL::parameters::fairing_continuity(0)
                    );

                    std::cout << "Post Adaptive Flat fairing: "
                        << (post_flat_fairing_success ? "SUCCESS" : "FAILED")
                        << std::endl;
                }


                if (fairing_success)
                    std::cout << "Fairing successful.\n";
                else
                    std::cout << "WARNING: Patch created, but fairing failed.\n";

                continue;
            }
        }
        catch (const std::exception& e)
        {
            std::cerr << "Advanced filling error: "
                      << e.what() << "\n";
        }

        // Second attempt: basic triangulation.
        std::cout << "Trying basic triangulation...\n";

        patch_faces.clear();
        patch_vertices.clear();

        try
        {
            PMP::triangulate_hole(
                test_mesh,
                h,
                CGAL::parameters::face_output_iterator(
                    std::back_inserter(patch_faces))
                .use_2d_constrained_delaunay_triangulation(false)
            );

            if (!patch_faces.empty())
            {
                ++filled;
                std::cout << "Basic triangulation succeeded.\n";
            }
            else
            {
                ++failed;
                std::cout << "Hole filling failed.\n";
            }
        }
        catch (const std::exception& e)
        {
            ++failed;
            std::cerr << "Basic filling error: "
                      << e.what() << "\n";
        }
    }

    std::cout << "\n================================\n";
    std::cout << "HOLE FILLING SUMMARY\n";
    std::cout << "Filled holes: " << filled << "\n";
    std::cout << "Failed holes: " << failed << "\n";

    std::size_t remaining_boundaries = 0;

    for (auto h : halfedges(test_mesh))
    {
        if (CGAL::is_border(h, test_mesh))
            ++remaining_boundaries;
    }

    std::cout << "Remaining boundary halfedges: "
              << remaining_boundaries << "\n";

    std::cout << "\nSaving repaired mesh...\n";

    if (!CGAL::IO::write_polygon_mesh(
            output,
            test_mesh,
            CGAL::parameters::stream_precision(17)))
    {
        std::cerr << "ERROR: Could not save output mesh.\n";
        return 4;
    }

    std::cout << "SUCCESS: Output saved to "
              << output << "\n";

    return failed == 0 ? 0 : 5;
}
