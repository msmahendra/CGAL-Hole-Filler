
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Polygon_mesh_processing/triangulate_hole.h>
#include <CGAL/Polygon_mesh_processing/triangulate_faces.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/Polygon_mesh_processing/border.h>
#include <CGAL/boost/graph/IO/polygon_mesh_io.h>
#include <CGAL/boost/graph/Euler_operations.h>
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/merge_border_vertices.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Polygon_mesh_processing/shape_predicates.h>
#include <CGAL/Polygon_mesh_processing/repair_degeneracies.h>
#include <CGAL/Polygon_mesh_processing/fair.h>
#include <CGAL/linear_least_squares_fitting_3.h>
#include <CGAL/Polygon_mesh_processing/bbox.h>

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
   

    const std::string input = argv[1];
    const std::string output = argv[2];

    Mesh mesh;

    std::cout << "Reading mesh...\n";

    if (!CGAL::IO::read_polygon_mesh(input, mesh) || mesh.is_empty())
    {
        std::cerr << "ERROR: Could not read mesh.\n";
        return 2;
    }
    std::cout << "Mesh loaded: "
              << num_vertices(mesh) << " vertices, "
              << num_faces(mesh) << " faces.\n";

    CGAL::Bbox_3 initial_bbox = PMP::bbox(mesh);
    double bbox_dx = initial_bbox.xmax() - initial_bbox.xmin();
    double bbox_dy = initial_bbox.ymax() - initial_bbox.ymin();
    double bbox_dz = initial_bbox.zmax() - initial_bbox.zmin();
    double mesh_bbox_diagonal = std::sqrt(bbox_dx * bbox_dx + bbox_dy * bbox_dy + bbox_dz * bbox_dz);
    std::cout << "Mesh bounding-box diagonal: " << mesh_bbox_diagonal << "\n";

    Mesh test_mesh = mesh;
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

    std::vector<Mesh::Halfedge_index> border_cycles;

    PMP::extract_boundary_cycles(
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
    std::size_t filled_adaptive_flat = 0;
    std::size_t holes_with_interior_adjusted = 0;
    std::size_t holes_post_fairing_succeeded = 0;
    std::size_t filled_fallback = 0;

    // Track failed boundary cycles using canonical ordered coordinate sequences to preserve multiplicity
    using PointCoord = std::tuple<double, double, double>;
    using CanonicalCycle = std::vector<PointCoord>;

    auto get_canonical_cycle = [](const std::vector<PointCoord>& pts) -> CanonicalCycle {
        if (pts.empty()) return pts;
        const std::size_t n = pts.size();
        CanonicalCycle best = pts;

        // Forward cyclic shifts
        for (std::size_t i = 1; i < n; ++i) {
            CanonicalCycle rot(n);
            for (std::size_t j = 0; j < n; ++j) {
                rot[j] = pts[(i + j) % n];
            }
            if (rot < best) best = rot;
        }

        // Reversed cyclic shifts
        CanonicalCycle rev = pts;
        std::reverse(rev.begin(), rev.end());
        for (std::size_t i = 0; i < n; ++i) {
            CanonicalCycle rot(n);
            for (std::size_t j = 0; j < n; ++j) {
                rot[j] = rev[(i + j) % n];
            }
            if (rot < best) best = rot;
        }
        return best;
    };

    std::set<CanonicalCycle> failed_boundary_cycles;

    while (true)
    {
        std::vector<Mesh::Halfedge_index> current_border_cycles;
        PMP::extract_boundary_cycles(
            test_mesh,
            std::back_inserter(current_border_cycles)
        );

        Mesh::Halfedge_index h = Mesh::null_halfedge();
        CanonicalCycle current_canonical;

        for (auto candidate_h : current_border_cycles)
        {
            if (!CGAL::is_border(candidate_h, test_mesh))
                continue;

            std::vector<PointCoord> cycle_coords;
            auto curr = candidate_h;
            do
            {
                auto pt = test_mesh.point(target(curr, test_mesh));
                cycle_coords.push_back({
                    CGAL::to_double(pt.x()),
                    CGAL::to_double(pt.y()),
                    CGAL::to_double(pt.z())
                });
                curr = next(curr, test_mesh);
            } while (curr != candidate_h);

            CanonicalCycle canonical = get_canonical_cycle(cycle_coords);
            if (failed_boundary_cycles.find(canonical) == failed_boundary_cycles.end())
            {
                h = candidate_h;
                current_canonical = std::move(canonical);
                break;
            }
        }

        if (h == Mesh::null_halfedge())
        {
            // All remaining boundary cycles have been attempted or none remain
            break;
        }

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
            std::cout << "\nBoundary is no longer border. Skipping.\n";
            failed_boundary_cycles.insert(current_canonical);
            continue;
        }

        std::cout << "\n================================\n";
        std::cout << "Processing boundary hole ("
                  << current_canonical.size() << " boundary vertices)\n";

        // Snapshot mesh state before advanced hole filling so fallback can start from a clean, valid state
        Mesh pre_advanced_mesh = test_mesh;

        std::vector<Mesh::Face_index> patch_faces;
        std::vector<Mesh::Vertex_index> patch_vertices;

        bool advanced_fill_success = false;

        // First attempt: triangulation, refinement and fairing (Adaptive Flat).
        try
        {
            PMP::triangulate_and_refine_hole(
                test_mesh,
                h,
                CGAL::parameters::face_output_iterator(
                    std::back_inserter(patch_faces))
                .vertex_output_iterator(
                    std::back_inserter(patch_vertices))
                .use_2d_constrained_delaunay_triangulation(false)
                .density_control_factor(0.75)
            );

            advanced_fill_success = !patch_faces.empty();

            std::cout << "Advanced patch faces: "
                      << patch_faces.size() << "\n";

            std::cout << "New patch vertices: "
                      << patch_vertices.size() << "\n";

            if (!patch_faces.empty())
            {
                ++filled;
                ++filled_adaptive_flat;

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

                    double t = 0.0;
                    if (transition_width > 1e-12)
                    {
                        t = (distance - transition_start_distance) / transition_width;
                        t = (std::max)(0.0, (std::min)(1.0, t));
                    }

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

                if (adjusted_vertices > 0)
                {
                    ++holes_with_interior_adjusted;
                }
                std::cout << "Adaptive Flat adjusted vertices: "
                    << adjusted_vertices << "\n";

                std::cout << "Maximum Adaptive Flat movement: "
                    << max_adjustment << "\n";
                if (mesh_bbox_diagonal > 1e-12)
                {
                    double rel_movement = (max_adjustment / mesh_bbox_diagonal) * 100.0;
                    std::cout << "Relative movement (% of bbox diagonal): "
                        << rel_movement << "%\n";
                }
                // Smooth the patch after Adaptive Flat
                if (!patch_vertices.empty())
                {
                    bool post_flat_fairing_success = PMP::fair(
                        test_mesh,
                        patch_vertices,
                        CGAL::parameters::fairing_continuity(0)
                    );

                    if (post_flat_fairing_success)
                    {
                        ++holes_post_fairing_succeeded;
                    }
                    std::cout << "Post Adaptive Flat fairing: "
                        << (post_flat_fairing_success ? "SUCCESS" : "FAILED")
                        << std::endl;
                }


                if (patch_vertices.empty())
                {
                    std::cout << "Adaptive Flat complete (no interior vertices to fair).\n";
                }

                continue;
            }
        }
        catch (const std::exception& e)
        {
            std::cerr << "Advanced filling error: "
                      << e.what() << "\n";
        }

        // Advanced filling failed or produced no patch.
        // Rollback to clean pre-attempt mesh state to avoid stale/corrupted topology.
        test_mesh = std::move(pre_advanced_mesh);

        // Find the boundary halfedge corresponding to this cycle on the clean mesh
        Mesh::Halfedge_index fallback_h = Mesh::null_halfedge();
        for (auto curr_h : halfedges(test_mesh))
        {
            if (CGAL::is_border(curr_h, test_mesh))
            {
                std::vector<PointCoord> coords;
                auto walk_h = curr_h;
                do
                {
                    auto pt = test_mesh.point(target(walk_h, test_mesh));
                    coords.push_back({
                        CGAL::to_double(pt.x()),
                        CGAL::to_double(pt.y()),
                        CGAL::to_double(pt.z())
                    });
                    walk_h = next(walk_h, test_mesh);
                } while (walk_h != curr_h);

                if (get_canonical_cycle(coords) == current_canonical)
                {
                    fallback_h = curr_h;
                    break;
                }
            }
        }

        if (fallback_h == Mesh::null_halfedge())
        {
            std::cerr << "Fallback error: could not relocate boundary halfedge on clean mesh.\n";
            failed_boundary_cycles.insert(current_canonical);
            ++failed;
            continue;
        }

        // Second attempt: basic triangulation fallback.
        std::cout << "Trying basic triangulation fallback...\n";

        patch_faces.clear();
        patch_vertices.clear();

        try
        {
            PMP::triangulate_hole(
                test_mesh,
                fallback_h,
                CGAL::parameters::face_output_iterator(
                    std::back_inserter(patch_faces))
                .use_2d_constrained_delaunay_triangulation(false)
            );

            if (!patch_faces.empty())
            {
                ++filled;
                ++filled_fallback;
                std::cout << "Basic triangulation succeeded.\n";
            }
            else
            {
                ++failed;
                failed_boundary_cycles.insert(current_canonical);
                std::cout << "Hole filling failed.\n";
            }
        }
        catch (const std::exception& e)
        {
            ++failed;
            failed_boundary_cycles.insert(current_canonical);
            std::cerr << "Basic filling error: "
                      << e.what() << "\n";
        }
    }

    std::cout << "\n================================\n";
    std::cout << "HOLE FILLING SUMMARY\n";
    std::cout << "Filled holes (total): " << filled << "\n";
    std::cout << "Holes filled by Adaptive Flat (primary): " << filled_adaptive_flat << "\n";
    std::cout << "  - of which had interior vertices adjusted: " << holes_with_interior_adjusted << "\n";
    std::cout << "  - of which post-flat fairing succeeded: " << holes_post_fairing_succeeded << "\n";
    std::cout << "Holes filled by basic triangulation fallback: " << filled_fallback << "\n";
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
