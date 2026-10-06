#include "AeroWingGenerator.hpp"

#include "../BoundingBox.hpp"
#include "../ClipperUtils.hpp"
#include "../Flow.hpp"
#include "../ExPolygon.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <tuple>

namespace Slic3r::AeroWing {

namespace {

bool valid_loop(const ExtrusionLoop &loop, bool allow_hole = false)
{
    if (loop.paths.empty() || (loop.loop_role() & elrAeroWing) ||
        (!allow_hole && (loop.loop_role() & elrPerimeterHole)))
        return false;
    for (const ExtrusionPath &path : loop.paths) {
        // Overhang detection may split a hole into normal and bridging wall
        // segments. Joining that contour preserves each segment's role and flow.
        const bool supported_overhang = allow_hole && path.role() == erOverhangPerimeter;
        if (path.polyline.points.size() < 2 || (is_bridge(path.role()) && !supported_overhang))
            return false;
    }
    for (size_t i = 0; i < loop.paths.size(); ++i)
        if (loop.paths[i].last_point() != loop.paths[(i + 1) % loop.paths.size()].first_point())
            return false;

    return true;
}

bool valid_tilt(double angle, double height)
{
    return std::isfinite(angle) && angle >= -89. && angle <= 89. &&
           std::isfinite(height) && height >= 0.;
}

bool valid_orientation(double angle)
{
    return std::isfinite(angle) && angle >= -180. && angle <= 180.;
}

void rotate_loop(ExtrusionLoop &loop, double radians)
{
    const double cosine = std::cos(radians), sine = std::sin(radians);
    for (ExtrusionPath &path : loop.paths)
        path.polyline.rotate(cosine, sine);
}

// Run the axis-aligned generator in a frame rotated about the object origin.
// Only commit a successful insertion, preserving the input exactly on skips
// and failures.
template<class Generate>
bool with_orientation(ExtrusionLoop &loop, double orientation_degrees, Generate generate)
{
    const double radians = orientation_degrees * PI / 180.;
    ExtrusionLoop result = loop;
    rotate_loop(result, -radians);
    if (!generate(result)) return false;
    if (result.loop_role() & elrAeroWing) {
        rotate_loop(result, radians);
        loop = std::move(result);
    }
    return true;
}

// Keep the original contour for all intersection and clearance calculations.
// Previously inserted fins are never treated as skin or trimmed by a later fin.
struct FinPosition { coord_t x; double width; };

// Find the first hole boundary across the whole two-pass fin width, not just
// its axis. This also catches a sloping boundary or a hole beside the return pass.
double first_hole_y(const Polygons &holes, double min_x, double max_x, double root_y)
{
    double first_y = std::numeric_limits<double>::infinity();
    for (const Polygon &hole : holes) {
        double min_y = std::numeric_limits<double>::infinity();
        double max_y = -std::numeric_limits<double>::infinity();
        for (size_t i = 0; i < hole.points.size(); ++i) {
            const Point &a = hole.points[i], &b = hole.points[(i + 1) % hole.points.size()];
            const double dx = double(b.x()) - double(a.x());
            double lo = 0., hi = 1.;
            if (dx == 0.) {
                if (a.x() < min_x || a.x() > max_x) continue;
            } else {
                const double t0 = (min_x - a.x()) / dx, t1 = (max_x - a.x()) / dx;
                lo = std::max(0., std::min(t0, t1));
                hi = std::min(1., std::max(t0, t1));
                if (lo > hi) continue;
            }
            const double y0 = a.y() + lo * double(b.y() - a.y());
            const double y1 = a.y() + hi * double(b.y() - a.y());
            min_y = std::min(min_y, std::min(y0, y1));
            max_y = std::max(max_y, std::max(y0, y1));
        }
        if (max_y >= root_y)
            first_y = std::min(first_y, std::max(root_y, min_y));
    }
    return first_y;
}

// Point `segment` of the rounded tip of a fin rooted at root: a half circle
// whose top is `length` above root, from the outward lane at x - 2 * radius to
// the return lane at x.
Vec2d tip_point(const Point &root, double length, double radius, int segment, int segments)
{
    const double angle = PI * (1. - double(segment) / segments);
    return Vec2d(double(root.x()) + radius * std::cos(angle) - radius,
                 double(root.y()) + length - radius + radius * std::sin(angle));
}

double segment_distance(const Vec2d &point, const Vec2d &a, const Vec2d &b)
{
    const Vec2d ab = b - a;
    const double squared_length = ab.squaredNorm();
    const double t = squared_length > 0. ? std::clamp((point - a).dot(ab) / squared_length, 0., 1.) : 0.;
    return (point - (a + t * ab)).norm();
}

// A bonded tip keeps exactly one extrusion spacing from its closest wall, not
// only from the wall straight above the fin axis: the round tip is closer to a
// wall falling toward the outward lane and further from one rising toward it.
// Move the tip until its closest wall is one spacing away and return its length,
// or a negative value when that fails, as for a wall running beside the tip.
double bonded_tip_length(const Polygon &contour, const Polygons &holes, const Point &root,
                         double length, double radius, double spacing, int segments)
{
    // Walls around the fin column. The tip moves by much less than this margin.
    std::vector<std::pair<Vec2d, Vec2d>> walls;
    const double margin = 2. * spacing;
    const double left = double(root.x()) - 2. * radius - margin, right = double(root.x()) + margin;
    const double top  = double(root.y()) + length + margin;
    auto collect = [&](const Points &points) {
        for (size_t i = 0; i < points.size(); ++i) {
            const Point &a = points[i], &b = points[(i + 1) % points.size()];
            if (std::max(a.x(), b.x()) < left || std::min(a.x(), b.x()) > right ||
                std::min(a.y(), b.y()) > top || std::max(a.y(), b.y()) < root.y())
                continue;
            walls.emplace_back(a.cast<double>(), b.cast<double>());
        }
    };
    collect(contour.points);
    for (const Polygon &hole : holes)
        collect(hole.points);
    auto gap = [&](double tip_length) {
        double closest = std::numeric_limits<double>::infinity();
        for (int i = 0; i <= segments; ++i) {
            const Vec2d point = tip_point(root, tip_length, radius, i, segments);
            for (const auto &[a, b] : walls)
                closest = std::min(closest, segment_distance(point, a, b));
        }
        return closest - spacing;
    };
    // Secant iteration from the estimate along the axis.
    constexpr double tolerance = 100.; // 1 um in internal units
    double previous_length = length, previous_gap = gap(length);
    if (std::abs(previous_gap) <= tolerance)
        return length;
    length += previous_gap;
    for (int iteration = 0; iteration < 12; ++iteration) {
        const double current_gap = gap(length);
        if (std::abs(current_gap) <= tolerance)
            return length;
        // Lowering the tip must open the gap; otherwise the closest wall is beside it.
        const double slope = (current_gap - previous_gap) / (length - previous_length);
        if (!(slope < 0.))
            return -1.;
        previous_length = length;
        previous_gap    = current_gap;
        length -= current_gap / slope;
    }
    return std::abs(gap(length)) <= tolerance ? length : -1.;
}

// Shortest fin, in extrusion widths from its root to the top of its tip, with
// room for the tapered root and the rounded tip along two separate passes.
constexpr double min_fin_widths = 3.;
// A hole tie only bridges the gap between the wall below and the hole wall, so
// it may be shorter: its root taper and tip still fit at two widths. This joins
// a rod tunnel about two line widths of material above the skin.
constexpr double min_tie_widths = 2.;

struct FinOptions {
    bool   bond_tip          = false;
    double min_length_widths = min_fin_widths;
    // Highest Y of the tip. A fin stopping at least one width below the far wall
    // is a stub beside a lightening hole: its tip is free, never bonded.
    double tip_limit         = std::numeric_limits<double>::infinity();
    // Keep clear of the fins placed before. The stub hanging opposite a fin
    // shares its site and skips this.
    bool   check_neighbours  = true;
};

// *stub is set when the fin was built as a stub rather than reaching the far wall,
// *at_hole when it was built up to a hole instead.
bool add_stiffener_at(ExtrusionLoop &loop, const Polygon &contour, const Polygons &allowed,
                      coord_t x, std::vector<bool> &is_fin, std::vector<FinPosition> &fins,
                      const Polygons &holes, const FinOptions &options, bool *stub = nullptr, bool *at_hole = nullptr)
{
    const bool bond_tip = options.bond_tip;
    const double min_length_widths = options.min_length_widths;
    if (stub != nullptr) *stub = false;
    if (at_hole != nullptr) *at_hole = false;
    std::vector<double> crossings;
    for (size_t i = 0; i < contour.points.size(); ++i) {
        const Point &a = contour.points[i], &b = contour.points[(i + 1) % contour.points.size()];
        if ((a.x() <= x && x < b.x()) || (b.x() <= x && x < a.x())) {
            const double t = double(x - a.x()) / double(b.x() - a.x());
            crossings.push_back(a.y() + t * double(b.y() - a.y()));
        }
    }
    std::sort(crossings.begin(), crossings.end());
    if (crossings.size() < 2 || crossings[1] <= crossings[0])
        return true;

    struct Crossing { double y; size_t path; size_t segment; };
    Crossing entry {crossings.front(), loop.paths.size(), 0};
    for (size_t p = 0; p < loop.paths.size() && entry.path == loop.paths.size(); ++p) {
        if (is_fin[p]) continue;
        const Points &points = loop.paths[p].polyline.points;
        for (size_t i = 1; i < points.size(); ++i) {
            const Point &a = points[i - 1], &b = points[i];
            // Half-open intervals count vertices once, and exclude vertical edges.
            if ((a.x() <= x && x < b.x()) || (b.x() <= x && x < a.x())) {
                const double t = double(x - a.x()) / double(b.x() - a.x());
                const double y = a.y() + t * double(b.y() - a.y());
                if (std::abs(y - entry.y) <= 2.) {
                    entry.path = p;
                    entry.segment = i - 1;
                    break;
                }
            }
        }
    }
    // The attachment may already have been replaced by a neighbouring fin.
    if (entry.path == loop.paths.size())
        return true;

    const ExtrusionPath &outer = loop.paths[entry.path];
    if (!std::isfinite(outer.width) || !std::isfinite(outer.height) ||
        outer.width <= 0. || outer.height <= 0. || outer.mm3_per_mm <= 0.)
        return false;
    const double spacing = scale_(Flow::rounded_rectangle_extrusion_spacing(outer.width, outer.height));
    const double width = scale_(outer.width);
    const Point root(x, coord_t(std::llround(entry.y)));
    const double hole_y = first_hole_y(holes, double(x) - spacing, double(x), entry.y);
    const double end_y  = std::min(crossings[1], hole_y);
    // Keep the existing rounded tip and one extrusion width of clearance to
    // the encountered perimeter, whether it belongs to the exterior or a hole.
    // A bonded tip keeps one extrusion spacing instead: it overlaps that wall
    // like adjacent perimeters and fuses with it.
    double length = end_y - entry.y - (bond_tip ? spacing : width);
    if (spacing <= 0.)
        return false;
    // A stub leaves at least one width of the gap to a full fin's tip. Where it
    // would be too short, the fin reaches the far wall instead.
    const double stub_length = options.tip_limit - double(root.y());
    const bool is_stub = stub_length + width <= length && stub_length >= min_length_widths * width;
    if (is_stub)
        length = stub_length;
    if (length < min_length_widths * width)
        return true;
    // Hole contour vertices are protected paths, but are not neighbouring fins.
    if (options.check_neighbours)
        for (const FinPosition &fin : fins) {
            const double separation = std::abs(double(root.x()) - double(fin.x));
            const double required = spacing + scale_(0.5 * (outer.width + fin.width));
            if (separation < required)
                return true;
        }

    const double radius = spacing / 2.;
    constexpr int cap_segments = 12;
    if (bond_tip && !is_stub) {
        length = bonded_tip_length(contour, holes, root, length, radius, spacing, cap_segments);
        if (length < min_length_widths * width)
            return true;
    }
    auto point = [&root](double dx, double dy) {
        return Point(root.x() + coord_t(std::llround(dx)), root.y() + coord_t(std::llround(dy)));
    };

    // Taper the junction and round the tip. Adjacent passes use normal flow
    // spacing instead of retracing the same segment with twice the material.
    Polyline fin;
    // The entry on the actual skin is determined below.
    fin.points = {root, point(-spacing, width)};
    for (int i = 0; i <= cap_segments; ++i) {
        const double angle = PI * (1. - double(i) / cap_segments);
        fin.points.push_back(point(radius * std::cos(angle) - radius, length - radius + radius * std::sin(angle)));
    }
    fin.points.push_back(point(0, width));
    fin.points.push_back(root);

    // Split only the chosen exterior segment and rotate to a stable attachment.
    // Do not use nearest-point splitting on the resulting self-touching loop.
    ExtrusionPaths paths;
    std::vector<bool> fin_flags;
    auto append_part = [&paths, &fin_flags](const ExtrusionPath &source, Points points) {
        points.erase(std::unique(points.begin(), points.end()), points.end());
        if (points.size() < 2)
            return;
        ExtrusionPath path = source;
        path.polyline = Polyline(std::move(points));
        paths.push_back(std::move(path));
        fin_flags.push_back(false);
    };
    const Points &points = outer.polyline.points;
    Points tail {root};
    tail.insert(tail.end(), points.begin() + entry.segment + 1, points.end());
    append_part(outer, std::move(tail));
    for (size_t i = 1; i < loop.paths.size(); ++i) {
        const size_t p = (entry.path + i) % loop.paths.size();
        paths.push_back(loop.paths[p]);
        fin_flags.push_back(is_fin[p]);
    }
    Points head(points.begin(), points.begin() + entry.segment + 1);
    head.push_back(root);
    append_part(outer, std::move(head));

    // Remove the return to root and all trailing exterior vertices closer than
    // spacing to it, including across path boundaries. Keep root fixed as the
    // distance reference, and discard paths that no longer contain a segment.
    const double spacing_squared = spacing * spacing;
    Point last_removed = root;
    ExtrusionPath connection_source = outer;
    // Set when the last removed segment belonged to a path dropped entirely.
    // Its replacement must keep that path's role and flow instead of extending
    // the preceding path, which may belong to a different skin segment.
    bool removed_whole_path = false;
    while (!paths.empty() &&
           (paths.back().last_point() - root).cast<double>().squaredNorm() < spacing_squared) {
        if (fin_flags.back())
            return true;
        last_removed = paths.back().last_point();
        paths.back().polyline.points.pop_back();
        removed_whole_path = paths.back().polyline.points.size() < 2;
        if (removed_whole_path) {
            connection_source = std::move(paths.back());
            paths.pop_back();
            fin_flags.pop_back();
        }
    }
    if (paths.empty())
        return true;

    // The retained vertex and last removed vertex straddle the spacing circle.
    // Intersect their actual skin segment with that circle. A chord directly
    // toward root can leave a concave contour depending on its tessellation.
    const Point retained = paths.back().last_point();
    const Vec2d inside = (last_removed - root).cast<double>();
    const Vec2d toward_retained = (retained - last_removed).cast<double>();
    double lo = 0., hi = 1.;
    for (int i = 0; i < 48; ++i) {
        const double t = 0.5 * (lo + hi);
        if ((inside + t * toward_retained).squaredNorm() < spacing_squared)
            lo = t;
        else
            hi = t;
    }
    const Vec2d entry_offset = inside + hi * toward_retained;
    const Point skin_entry = point(entry_offset.x(), entry_offset.y());
    if (skin_entry != retained) {
        if (removed_whole_path || fin_flags.back())
            append_part(connection_source, Points {retained, skin_entry});
        else
            paths.back().polyline.points.push_back(skin_entry);
    }
    fin.points.front() = skin_entry;

    // Validate the new connection too, including on concave sections.
    // Two integer units accommodate rounding of the attachment on the edge.
    // All edits are still local: insufficient clearance leaves loop unchanged.
    if (!diff_pl(fin, allowed).empty())
        return true;

    ExtrusionPath stiffener = outer;
    stiffener.polyline = std::move(fin);
    paths.push_back(std::move(stiffener));
    fin_flags.push_back(true);
    fins.push_back({x, outer.width});
    loop.paths = std::move(paths);
    is_fin = std::move(fin_flags);
    if (stub != nullptr) *stub = is_stub;
    if (at_hole != nullptr) *at_hole = !is_stub && hole_y < crossings[1];
    return true;
}

// Turn by 180 degrees about the origin, exactly: the wall above becomes the one below.
void turn_over(Points &points)
{
    for (Point &point : points) point = Point(-point.x(), -point.y());
}

void turn_over(ExtrusionLoop &loop)
{
    for (ExtrusionPath &path : loop.paths) turn_over(path.polyline.points);
}

void turn_over(Polygons &polygons)
{
    for (Polygon &polygon : polygons) turn_over(polygon.points);
}

} // namespace

bool add_stiffener(ExtrusionLoop &loop, double angle_degrees, double height_from_first_spiral_layer,
                   double orientation_degrees)
{
    if (!valid_orientation(orientation_degrees)) return false;
    if (orientation_degrees != 0.)
        return with_orientation(loop, orientation_degrees, [&](ExtrusionLoop &rotated) {
            return add_stiffener(rotated, angle_degrees, height_from_first_spiral_layer);
        });
    if (!valid_loop(loop) || !valid_tilt(angle_degrees, height_from_first_spiral_layer))
        return false;
    Polygon contour = loop.polygon();
    if (!contour.is_valid() || contour.area() == 0.) return false;
    contour.make_counter_clockwise();
    const BoundingBox bounds = get_extents(contour);
    const coord_t center_x = bounds.min.x() + (bounds.max.x() - bounds.min.x()) / 2;
    const double shifted_x = double(center_x) + scale_(height_from_first_spiral_layer * std::tan(angle_degrees * PI / 180.));
    if (!std::isfinite(shifted_x)) return false;
    if (shifted_x <= bounds.min.x() || shifted_x >= bounds.max.x()) return true;
    const coord_t x = coord_t(std::llround(shifted_x));
    if (x <= bounds.min.x() || x >= bounds.max.x()) return true;
    std::vector<bool> is_fin(loop.paths.size(), false);
    std::vector<FinPosition> fins;
    if (!add_stiffener_at(loop, contour, offset(contour, 2.f), x, is_fin, fins, {}, FinOptions())) return false;
    if (std::find(is_fin.begin(), is_fin.end(), true) != is_fin.end())
        loop.set_loop_role(loop.loop_role() | elrAeroWing);
    return true;
}

// Hole ties outrank every other stiffener: a rod tunnel is structural.
constexpr int tie_priority = std::numeric_limits<int>::max();

// Stiffeners too close to one with a higher priority, or with the same priority
// but earlier in traversal order, are omitted. Only those that cannot be built
// release their neighbours, so the result does not depend on the insertion order.
static bool add_layout(ExtrusionLoop &loop, const Polygon &contour, const Polygons &allowed,
                       std::vector<bool> &is_fin, const StiffenerLayout &layout,
                       double height_from_first_spiral_layer, coord_t grid_origin_x, const Polygons &holes = {})
{
    const BoundingBox bounds = get_extents(contour);
    std::vector<StiffenerSite> candidates = layout.sites;
    for (const StiffenerGrid &grid : layout.grids) {
        if (!valid_tilt(grid.angle_degrees, height_from_first_spiral_layer) ||
            !std::isfinite(grid.spacing_mm) || grid.spacing_mm < 0.1)
            return false;
        const double pitch = scale_(grid.spacing_mm);
        const double shift = scale_(height_from_first_spiral_layer * std::tan(grid.angle_degrees * PI / 180.));
        if (!std::isfinite(pitch) || !std::isfinite(shift)) return false;
        // An infinite grid covers every layer, even when its central fin has left
        // the section. Reduce its phase instead of iterating over out-of-bounds fins.
        const double phase = std::fmod(double(grid_origin_x) + shift, pitch);
        const double first_x = phase + (std::floor((double(bounds.min.x()) - phase) / pitch) + 1.) * pitch;
        for (size_t i = 0; ; ++i) {
            const double candidate_x = first_x + double(i) * pitch;
            if (candidate_x >= bounds.max.x()) break;
            candidates.push_back({coord_t(std::llround(candidate_x)), 0});
        }
    }
    if (layout.tie_holes)
        for (const Polygon &hole : holes) {
            // The axis of the hole's connector, see connect_holes().
            const BoundingBox hole_bounds = get_extents(hole);
            candidates.push_back({hole_bounds.min.x() + (hole_bounds.max.x() - hole_bounds.min.x()) / 2, tie_priority});
        }

    struct Placement {
        StiffenerSite site;
        double y;
        size_t path;
        double segment;
        double width;
        double spacing;
    };
    // Whether a fin's two passes, from one spacing before x up to x, touch a
    // range reserved for the servo cover.
    auto in_reserved = [&layout](coord_t x, double spacing) {
        return std::any_of(layout.reserved.begin(), layout.reserved.end(), [&](const std::pair<coord_t, coord_t> &range) {
            return double(x) - spacing <= double(range.second) && double(x) >= double(range.first);
        });
    };
    std::vector<Placement> placements;
    for (const StiffenerSite &candidate : candidates) {
        const coord_t x = candidate.x;
        if (x <= bounds.min.x() || x >= bounds.max.x()) continue;
        Placement placement {candidate, 0., loop.paths.size(), 0., 0., 0.};
        for (size_t p = 0; p < loop.paths.size(); ++p) {
            if (is_fin[p]) continue;
            const Points &points = loop.paths[p].polyline.points;
            for (size_t j = 1; j < points.size(); ++j) {
                const Point &a = points[j - 1], &b = points[j];
                if ((a.x() <= x && x < b.x()) || (b.x() <= x && x < a.x())) {
                    const double t = double(x - a.x()) / double(b.x() - a.x());
                    const double y = a.y() + t * double(b.y() - a.y());
                    if (placement.path == loop.paths.size() || y < placement.y)
                        placement = {candidate, y, p, double(j - 1) + t, 0., 0.};
                }
            }
        }
        if (placement.path == loop.paths.size()) continue;
        const ExtrusionPath &path = loop.paths[placement.path];
        if (!std::isfinite(path.width) || !std::isfinite(path.height) ||
            path.width <= 0. || path.height <= 0. || path.mm3_per_mm <= 0.)
            return false;
        placement.width   = scale_(path.width);
        placement.spacing = scale_(Flow::rounded_rectangle_extrusion_spacing(path.width, path.height));
        if (candidate.priority < servo_cover_priority && in_reserved(x, placement.spacing)) continue;
        placements.push_back(placement);
    }
    // Insert in perimeter traversal order, including clockwise loops. Otherwise
    // a connection on a long edge could consume a later fin's attachment.
    std::sort(placements.begin(), placements.end(), [](const Placement &a, const Placement &b) {
        return a.path != b.path ? a.path < b.path : a.segment < b.segment;
    });
    // Coincident stiffeners are printed once, with the higher priority and its hole.
    std::vector<Placement> unique;
    for (const Placement &placement : placements) {
        if (!unique.empty() && unique.back().site.x == placement.site.x) {
            if (placement.site.priority > unique.back().site.priority)
                unique.back().site = placement.site;
        } else
            unique.push_back(placement);
    }

    std::vector<size_t> preference(unique.size());
    std::iota(preference.begin(), preference.end(), size_t(0));
    std::stable_sort(preference.begin(), preference.end(), [&unique](size_t a, size_t b) {
        return unique[a].site.priority > unique[b].site.priority;
    });
    std::vector<bool> infeasible(unique.size(), false);
    for (;;) {
        std::vector<bool> chosen(unique.size(), false), crowding(unique.size(), false);
        std::vector<size_t> accepted;
        for (size_t i : preference) {
            if (infeasible[i]) continue;
            const auto blocker = std::find_if(accepted.begin(), accepted.end(), [&](size_t j) {
                const double separation = std::abs(double(unique[i].site.x) - double(unique[j].site.x));
                return separation < std::max(unique[i].spacing, unique[j].spacing) + 0.5 * (unique[i].width + unique[j].width);
            });
            if (blocker == accepted.end()) {
                chosen[i] = true;
                accepted.push_back(i);
            } else
                crowding[*blocker] = true;
        }
        ExtrusionLoop result = loop;
        std::vector<bool> result_is_fin = is_fin;
        std::vector<FinPosition> fins;
        // Stiffeners built as stubs below a lightening hole, and those joining
        // both walls that stopped at a hole of the section.
        std::vector<size_t> stubs, below_holes;
        bool retry = false;
        for (size_t i = 0; i < unique.size(); ++i) {
            if (!chosen[i]) continue;
            const StiffenerSite &site = unique[i].site;
            FinOptions options;
            options.bond_tip          = layout.bond_tips;
            options.min_length_widths = site.priority == tie_priority || site.both_walls ? min_tie_widths : min_fin_widths;
            if (site.has_hole())
                options.tip_limit = double(site.hole_bottom);
            const size_t placed = fins.size();
            bool stub = false, at_hole = false;
            if (!add_stiffener_at(result, contour, allowed, site.x, result_is_fin, fins, holes, options, &stub, &at_hole))
                return false;
            if (fins.size() == placed) {
                infeasible[i] = true;
                // Only a stiffener that crowded out a neighbour requires a new choice.
                retry |= crowding[i];
            } else if (stub)
                stubs.push_back(i);
            else if (at_hole && site.both_walls)
                below_holes.push_back(i);
        }
        if (retry)
            continue;
        if (!stubs.empty() || !below_holes.empty()) {
            // Across each lightening hole, a second stub hangs from the wall above;
            // above a hole of the section, a second tie. Turned over, that wall is
            // the lowest one and the stub or tie an ordinary fin, placed so that its
            // two passes line up with those of the stiffener below.
            Polygon  turned_contour = contour;
            Polygons turned_allowed = allowed, turned_holes = holes;
            turn_over(turned_contour.points);
            turn_over(turned_allowed);
            turn_over(turned_holes);
            turn_over(result);
            std::vector<FinPosition> hanging;
            bool rebuild = false;
            for (size_t i : stubs) {
                FinOptions options;
                options.tip_limit        = -double(unique[i].site.hole_top);
                options.check_neighbours = false;
                const coord_t x = coord_t(std::llround(unique[i].spacing)) - unique[i].site.x;
                const size_t placed = hanging.size();
                bool stub = false;
                if (!add_stiffener_at(result, turned_contour, turned_allowed, x, result_is_fin, hanging, turned_holes, options, &stub))
                    return false;
                if (hanging.size() == placed || !stub) {
                    // No room above: print that layer of the stiffener without its hole.
                    unique[i].site.hole_bottom = unique[i].site.hole_top = 0;
                    rebuild = true;
                }
            }
            if (rebuild)
                continue;
            for (size_t i : below_holes) {
                // Without room above the hole, the tie below still joins it to one wall.
                FinOptions options;
                options.bond_tip          = layout.bond_tips;
                options.min_length_widths = min_tie_widths;
                options.check_neighbours  = false;
                const coord_t x = coord_t(std::llround(unique[i].spacing)) - unique[i].site.x;
                if (!add_stiffener_at(result, turned_contour, turned_allowed, x, result_is_fin, hanging, turned_holes, options))
                    return false;
            }
            turn_over(result);
        }
        loop   = std::move(result);
        is_fin = std::move(result_is_fin);
        return true;
    }
}

bool add_stiffeners(ExtrusionLoop &loop, double spacing_mm, double angle_degrees,
                    double height_from_first_spiral_layer, coord_t grid_origin_x, double orientation_degrees)
{
    return add_stiffeners(loop, std::vector<StiffenerGrid>{{spacing_mm, angle_degrees}},
                          height_from_first_spiral_layer, grid_origin_x, orientation_degrees);
}

bool add_stiffeners(ExtrusionLoop &loop, const std::vector<StiffenerGrid> &grids,
                    double height_from_first_spiral_layer, coord_t grid_origin_x, double orientation_degrees)
{
    if (grids.empty()) return false;
    StiffenerLayout layout;
    layout.grids = grids;
    return add_stiffeners(loop, layout, height_from_first_spiral_layer, grid_origin_x, orientation_degrees);
}

bool add_stiffeners(ExtrusionLoop &loop, const StiffenerLayout &layout,
                    double height_from_first_spiral_layer, coord_t grid_origin_x, double orientation_degrees)
{
    if (!valid_orientation(orientation_degrees)) return false;
    if (orientation_degrees != 0.)
        return with_orientation(loop, orientation_degrees, [&](ExtrusionLoop &rotated) {
            return add_stiffeners(rotated, layout, height_from_first_spiral_layer, grid_origin_x);
        });
    if (!valid_loop(loop)) return false;
    Polygon contour = loop.polygon();
    if (!contour.is_valid() || contour.area() == 0.) return false;
    contour.make_counter_clockwise();
    ExtrusionLoop result = loop;
    std::vector<bool> is_fin(result.paths.size(), false);
    if (!add_layout(result, contour, offset(contour, 2.f), is_fin, layout,
                    height_from_first_spiral_layer, grid_origin_x)) return false;
    if (std::find(is_fin.begin(), is_fin.end(), true) != is_fin.end()) {
        result.set_loop_role(result.loop_role() | elrAeroWing);
        loop = std::move(result);
    }
    return true;
}

namespace {

// Shortest hole connector, in extrusion widths, between the centre lines of a
// hole wall and the wall it is joined to. At one width the two walls touch
// without overlapping: the material between the hole and the surface is two
// line widths thick. Below two widths the outward lane tapers into both walls.
constexpr double min_connector_widths = 1.;

struct HoleCrossing {
    size_t path;
    size_t segment;
    Point point;
};

std::vector<HoleCrossing> hole_crossings(const ExtrusionPaths &paths, coord_t x)
{
    std::vector<HoleCrossing> crossings;
    for (size_t p = 0; p < paths.size(); ++p) {
        const Points &points = paths[p].polyline.points;
        for (size_t i = 1; i < points.size(); ++i) {
            const Point &a = points[i - 1], &b = points[i];
            if ((a.x() <= x && x < b.x()) || (b.x() <= x && x < a.x())) {
                const double t = double(x - a.x()) / double(b.x() - a.x());
                crossings.push_back({p, i - 1, Point(x, coord_t(std::llround(a.y() + t * double(b.y() - a.y()))))});
            }
        }
    }
    std::sort(crossings.begin(), crossings.end(), [](const HoleCrossing &a, const HoleCrossing &b) {
        return a.point.y() < b.point.y();
    });
    return crossings;
}

// Split the exact selected contour segment; retain its flow and all vertices.
// Owners distinguish the original exterior (0), holes (1..N), and connectors (-1).
void rotate_at(const ExtrusionPaths &paths, const std::vector<int> &owners, const HoleCrossing &at,
               ExtrusionPaths &out, std::vector<int> &out_owners)
{
    auto append = [&](Points points) {
        points.erase(std::unique(points.begin(), points.end()), points.end());
        if (points.size() < 2) return;
        ExtrusionPath part = paths[at.path];
        part.polyline = Polyline(std::move(points));
        out.push_back(std::move(part));
        out_owners.push_back(owners[at.path]);
    };
    const Points &points = paths[at.path].polyline.points;
    Points tail {at.point};
    tail.insert(tail.end(), points.begin() + at.segment + 1, points.end());
    append(std::move(tail));
    for (size_t i = 1; i < paths.size(); ++i) {
        const size_t p = (at.path + i) % paths.size();
        out.push_back(paths[p]);
        out_owners.push_back(owners[p]);
    }
    Points head(points.begin(), points.begin() + at.segment + 1);
    head.push_back(at.point);
    append(std::move(head));
}

// Remove the approach to root within one lane spacing, stopping on the actual
// boundary segment. Never trim a connector or a different contour.
bool trim_attachment(ExtrusionPaths &paths, std::vector<int> &owners,
                     const Point &root, double spacing, int owner)
{
    if (paths.empty()) return false;
    const double distance_squared = spacing * spacing;
    Point last_removed = root;
    ExtrusionPath source = paths.back();
    // As for fins: a segment of a path removed entirely keeps that path's flow,
    // even if the preceding path belongs to the same contour.
    bool removed_whole_path = false;
    while (!paths.empty() && (paths.back().last_point() - root).cast<double>().squaredNorm() < distance_squared) {
        if (owners.back() != owner) return false;
        last_removed = paths.back().last_point();
        paths.back().polyline.points.pop_back();
        removed_whole_path = paths.back().polyline.points.size() < 2;
        if (removed_whole_path) {
            source = std::move(paths.back());
            paths.pop_back();
            owners.pop_back();
        }
    }
    if (paths.empty()) return false;
    const Point retained = paths.back().last_point();
    const Vec2d inside = (last_removed - root).cast<double>();
    const Vec2d direction = (retained - last_removed).cast<double>();
    double lo = 0., hi = 1.;
    for (int i = 0; i < 48; ++i) {
        const double t = (lo + hi) * 0.5;
        if ((inside + t * direction).squaredNorm() < distance_squared) lo = t;
        else hi = t;
    }
    const Vec2d offset = inside + hi * direction;
    const Point entry(root.x() + coord_t(std::llround(offset.x())), root.y() + coord_t(std::llround(offset.y())));
    if (entry != retained) {
        if (!removed_whole_path && owners.back() == owner)
            paths.back().polyline.points.push_back(entry);
        else {
            source.polyline = Polyline {retained, entry};
            paths.push_back(std::move(source));
            owners.push_back(owner);
        }
    }
    return true;
}

void reverse_paths(ExtrusionPaths &paths, std::vector<int> &owners)
{
    std::reverse(paths.begin(), paths.end());
    std::reverse(owners.begin(), owners.end());
    for (ExtrusionPath &path : paths) path.reverse();
}

} // namespace

bool connect_holes(ExtrusionLoop &outer, const std::vector<ExtrusionLoop> &holes,
                   double spacing_mm, double angle_degrees,
                   double height_from_first_spiral_layer, coord_t grid_origin_x, double orientation_degrees)
{
    return connect_holes(outer, holes, std::vector<StiffenerGrid>{{spacing_mm, angle_degrees}},
                         height_from_first_spiral_layer, grid_origin_x, orientation_degrees);
}

bool connect_holes(ExtrusionLoop &outer, const std::vector<ExtrusionLoop> &holes,
                   const std::vector<StiffenerGrid> &grids,
                   double height_from_first_spiral_layer, coord_t grid_origin_x, double orientation_degrees)
{
    if (grids.empty()) return false;
    StiffenerLayout layout;
    layout.grids = grids;
    return connect_holes(outer, holes, layout, height_from_first_spiral_layer, grid_origin_x, orientation_degrees);
}

bool connect_holes(ExtrusionLoop &outer, const std::vector<ExtrusionLoop> &holes,
                   const StiffenerLayout &layout,
                   double height_from_first_spiral_layer, coord_t grid_origin_x, double orientation_degrees)
{
    if (!valid_orientation(orientation_degrees)) return false;
    if (orientation_degrees != 0.)
        return with_orientation(outer, orientation_degrees, [&](ExtrusionLoop &rotated) {
            std::vector<ExtrusionLoop> rotated_holes = holes;
            for (ExtrusionLoop &hole : rotated_holes)
                rotate_loop(hole, -orientation_degrees * PI / 180.);
            return connect_holes(rotated, rotated_holes, layout, height_from_first_spiral_layer, grid_origin_x);
        });
    if (holes.empty())
        return add_stiffeners(outer, layout, height_from_first_spiral_layer, grid_origin_x);
    if (!valid_loop(outer)) return false;

    std::vector<ExtrusionLoop> boundaries;
    boundaries.reserve(holes.size() + 1);
    boundaries.push_back(outer);
    boundaries.back().make_counter_clockwise();
    ExPolygon material(boundaries.front().polygon());
    for (const ExtrusionLoop &hole : holes) {
        if (!valid_loop(hole, true)) return false;
        Polygon polygon = hole.polygon();
        if (!polygon.is_valid() || polygon.area() == 0.) return false;
        polygon.make_clockwise();
        material.holes.push_back(std::move(polygon));
        boundaries.push_back(hole);
        boundaries.back().make_clockwise();
    }
    std::vector<const ExtrusionLoop *> originals;
    for (const ExtrusionLoop &boundary : boundaries) originals.push_back(&boundary);
    if (!material.is_valid()) return false;
    // The printable domain excludes the interiors of every hole. Two internal
    // units allow rounding at perimeter centreline attachment points.
    const Polygons allowed = offset(material, 2.f);
    ExtrusionLoop result = boundaries.front();
    std::vector<int> owners(result.paths.size(), 0);
    std::vector<bool> connected(originals.size(), false);
    connected[0] = true;
    Polygons connector_clearance;

    for (size_t remaining = holes.size(); remaining > 0; --remaining) {
        struct Join {
            size_t child = 0;
            ExtrusionPaths paths;
            std::vector<int> owners;
            Polyline outbound;
            Polyline inbound;
            double width = 0.;
            double length = 0.;
        } best;

        for (size_t child = 1; child < originals.size(); ++child) {
            if (connected[child]) continue;
            const BoundingBox bounds = get_extents(material.holes[child - 1]);
            const coord_t x = bounds.min.x() + (bounds.max.x() - bounds.min.x()) / 2;
            const auto child_crossings = hole_crossings(originals[child]->paths, x);
            if (child_crossings.size() < 2 || child_crossings.front().point.y() == child_crossings.back().point.y())
                continue;
            // Approach from +Y: attach to the upper side of the hole and look
            // for a connected boundary above it (exterior or preceding hole).
            const HoleCrossing &to = child_crossings.back();
            for (size_t parent = 0; parent < originals.size(); ++parent) {
                if (!connected[parent]) continue;
                for (const HoleCrossing &from : hole_crossings(originals[parent]->paths, x)) {
                    const double length = double(from.point.y()) - double(to.point.y());
                    if (length <= 0. || (best.child != 0 && length >= best.length)) continue;
                    const ExtrusionPath &source = originals[parent]->paths[from.path];
                    if (!std::isfinite(source.width) || !std::isfinite(source.height) ||
                        source.width <= 0. || source.height <= 0. || source.mm3_per_mm <= 0.) return false;
                    const double width = scale_(source.width);
                    // A preceding hole may provide a bridging wall segment.
                    // The connector inherits its flow, so use its round-strand spacing.
                    const double lane_spacing = scale_(is_bridge(source.role())
                        ? Flow::bridge_extrusion_spacing(source.width)
                        : Flow::rounded_rectangle_extrusion_spacing(source.width, source.height));
                    if (lane_spacing <= 0. || length <= min_connector_widths * width) continue;
                    HoleCrossing active_from = from;
                    bool found = false;
                    for (const HoleCrossing &candidate : hole_crossings(result.paths, x)) {
                        if (owners[candidate.path] == int(parent) &&
                            (candidate.point - from.point).cast<double>().norm() <= 2.) {
                            active_from = candidate;
                            found = true;
                            break;
                        }
                    }
                    if (!found) continue;
                    ExtrusionPaths parent_paths, child_paths;
                    std::vector<int> parent_owners, child_owners;
                    rotate_at(result.paths, owners, active_from, parent_paths, parent_owners);
                    if (!trim_attachment(parent_paths, parent_owners, active_from.point, lane_spacing, int(parent))) continue;
                    const ExtrusionPaths &boundary = originals[child]->paths;
                    rotate_at(boundary, std::vector<int>(boundary.size(), int(child)), to, child_paths, child_owners);
                    // Cut the beginning of the clockwise hole traversal. Arrive
                    // at the +X port and leave at the central port after the lap.
                    reverse_paths(child_paths, child_owners);
                    if (!trim_attachment(child_paths, child_owners, to.point, lane_spacing, int(child))) {
                        // The hole is too small to keep distinct entry/exit ports.
                        // Rebuild without it so it no longer blocks other joins or fins.
                        std::vector<ExtrusionLoop> remaining_holes = holes;
                        remaining_holes.erase(remaining_holes.begin() + (child - 1));
                        if (!connect_holes(outer, remaining_holes, layout,
                                           height_from_first_spiral_layer, grid_origin_x)) return false;
                        // Commit the closed hole even if no holes or grid fins remain.
                        outer.set_loop_role(outer.loop_role() | elrAeroWing);
                        return true;
                    }
                    reverse_paths(child_paths, child_owners);
                    const Polyline inbound {child_paths.back().last_point(), parent_paths.front().first_point()};
                    if (!diff_pl(inbound, allowed).empty()) continue;
                    // The exterior is CCW and holes are CW. Approaching a hole
                    // from +Y must therefore use the +X lane on the outward leg
                    // and the centre line on return. The opposite pairing crosses
                    // the contour traversal at the attachments.
                    const coord_t lane_x = x + coord_t(std::llround(lane_spacing));
                    // Taper the outward lane by one width below its exterior end and
                    // above its hole port. When those attachment points are closer
                    // than two widths, the taper points meet halfway between them.
                    const Point lane_start = parent_paths.back().last_point();
                    const Point lane_end   = child_paths.front().first_point();
                    // Truncate so that rounding never reverses the two taper points.
                    const coord_t taper = coord_t(std::min(width, 0.5 * (double(lane_start.y()) - double(lane_end.y()))));
                    if (taper <= 0) continue;
                    Points outbound_points {lane_start, Point(lane_x, lane_start.y() - taper),
                                            Point(lane_x, lane_end.y() + taper), lane_end};
                    outbound_points.erase(std::unique(outbound_points.begin(), outbound_points.end()), outbound_points.end());
                    Polyline outbound(std::move(outbound_points));
                    if (!diff_pl(outbound, allowed).empty()) continue;
                    // Do not switch lanes to squeeze past another connector:
                    // preserve the winding-compatible order and reject that route.
                    if (!intersection_pl(outbound, connector_clearance).empty() ||
                        !intersection_pl(inbound, connector_clearance).empty()) continue;
                    ExtrusionPath connector = source;
                    connector.polyline = outbound;
                    parent_paths.push_back(connector);
                    parent_owners.push_back(-1);
                    for (ExtrusionPath &path : child_paths) parent_paths.push_back(std::move(path));
                    parent_owners.insert(parent_owners.end(), child_owners.begin(), child_owners.end());
                    connector.polyline = inbound;
                    parent_paths.push_back(std::move(connector));
                    parent_owners.push_back(-1);
                    best = {child, std::move(parent_paths), std::move(parent_owners),
                            std::move(outbound), inbound, source.width, length};
                }
            }
        }
        // Larger holes still require a route through the available material.
        if (best.child == 0) return false;

        const Polygons clearance = offset(Polylines {best.outbound, best.inbound}, float(scale_(best.width)));
        connector_clearance.insert(connector_clearance.end(), clearance.begin(), clearance.end());
        result.paths = std::move(best.paths);
        owners = std::move(best.owners);
        connected[best.child] = true;
    }

    // Keep the layer seam on the exterior, even when the last join attached a
    // hole to another hole and temporarily rotated the loop to that boundary.
    for (size_t p = 0; p < owners.size(); ++p) {
        if (owners[p] != 0) continue;
        ExtrusionPaths paths;
        std::vector<int> exterior_first_owners;
        rotate_at(result.paths, owners, HoleCrossing {p, 0, result.paths[p].first_point()}, paths, exterior_first_owners);
        result.paths = std::move(paths);
        owners = std::move(exterior_first_owners);
        break;
    }

    // Ordinary grid fins must avoid both holes and the dedicated connectors.
    std::vector<bool> is_fin;
    is_fin.reserve(owners.size());
    for (int owner : owners) is_fin.push_back(owner != 0);
    const Polygons grid_allowed = diff(allowed, connector_clearance);
    if (!add_layout(result, material.contour, grid_allowed, is_fin, layout,
                    height_from_first_spiral_layer, grid_origin_x, material.holes)) return false;
    result.set_loop_role(result.loop_role() | elrAeroWing);
    outer = std::move(result);
    return true;
}

bool is_negligible_island(double area, double main_area, double extrusion_width_mm)
{
    const double max_area = sqr(scale_(4. * extrusion_width_mm));
    return std::isfinite(area) && std::isfinite(main_area) && area >= 0. &&
           area <= 0.05 * main_area && area <= max_area;
}

namespace {

// Automatic placement samples each section along X. A sample's height is the
// room for a fin rooted on the lowest wall: the distance to the next wall above
// it, ignoring holes, which only shorten fins. A cell is a run of samples at
// least a neck high, bounded by the section's edges or by a neck such as a
// living hinge.
struct Cell {
    double              x_first = 0.; // mm, X of the first sample
    double              step    = 0.; // mm between samples
    std::vector<double> height;       // mm, at every sample
    std::vector<double> low;          // mm, Y of the lowest wall at every sample
    // Distance along the cell weighted by the square root of the relative
    // height: equal steps give panels of equal buckling margin under bending.
    std::vector<double> panel;
    double              ridge    = 0.; // mm, X of the thickest station
    double              thickest = 0.; // mm, height there

    double x_last() const { return x_first + double(height.size() - 1) * step; }
    double length() const { return panel.back(); }
    double interpolate(const std::vector<double> &values, double x) const
    {
        const double u = std::clamp((x - x_first) / step, 0., double(values.size() - 1));
        const size_t k = std::min(size_t(u), values.size() - 2);
        return values[k] + (u - double(k)) * (values[k + 1] - values[k]);
    }
    double height_at(double x) const { return interpolate(height, x); }
    double low_at(double x) const { return interpolate(low, x); }
    double panel_at(double x) const { return interpolate(panel, x); }
    double x_at_panel(double distance) const
    {
        distance = std::clamp(distance, 0., length());
        const size_t above = std::min(size_t(std::upper_bound(panel.begin(), panel.end(), distance) - panel.begin()),
                                      panel.size() - 1);
        const size_t k = std::max(above, size_t(1)) - 1;
        const double span = panel[k + 1] - panel[k];
        return x_first + step * (double(k) + (span > 0. ? (distance - panel[k]) / span : 0.));
    }
};

std::vector<Cell> section_cells(const Polygon &contour, double x_origin, double step, double neck)
{
    // Probe the room for a fin on the sample grid and just beside every vertex.
    // It changes linearly between vertices, so a neck as narrow as the tip of a
    // V notch, e.g. a living hinge, shows up beside a vertex between two samples.
    constexpr double beside = 1e-4;
    double min_x = std::numeric_limits<double>::infinity(), max_x = -min_x;
    for (const Point &point : contour.points) {
        min_x = std::min(min_x, unscale<double>(point.x()));
        max_x = std::max(max_x, unscale<double>(point.x()));
    }
    const auto first_sample = (long long)std::ceil((min_x - x_origin) / step);
    const auto last_sample  = (long long)std::floor((max_x - x_origin) / step);
    if (last_sample - first_sample < 1) return {};
    std::vector<double> probes;
    for (long long sample = first_sample; sample <= last_sample; ++sample)
        probes.push_back(x_origin + double(sample) * step);
    const size_t samples = probes.size();
    for (const Point &point : contour.points) {
        probes.push_back(unscale<double>(point.x()) - beside);
        probes.push_back(unscale<double>(point.x()) + beside);
    }
    std::vector<size_t> order(probes.size());
    std::iota(order.begin(), order.end(), size_t(0));
    std::sort(order.begin(), order.end(), [&probes](size_t a, size_t b) { return probes[a] < probes[b]; });
    std::vector<double> sorted(probes.size());
    for (size_t k = 0; k < order.size(); ++k) sorted[k] = probes[order[k]];

    // Crossings of the contour with every probed vertical line, as (probe, Y).
    // Half-open intervals count vertices once, as for fins.
    std::vector<std::pair<size_t, double>> crossings;
    const size_t count = contour.points.size();
    for (size_t i = 0; i < count; ++i) {
        const Vec2d a = unscaled(contour.points[i]), b = unscaled(contour.points[(i + 1) % count]);
        if (a.x() == b.x()) continue;
        const double lo = std::min(a.x(), b.x()), hi = std::max(a.x(), b.x());
        for (size_t k = size_t(std::lower_bound(sorted.begin(), sorted.end(), lo) - sorted.begin());
             k < sorted.size() && sorted[k] < hi; ++k)
            crossings.emplace_back(order[k], a.y() + (sorted[k] - a.x()) / (b.x() - a.x()) * (b.y() - a.y()));
    }
    std::sort(crossings.begin(), crossings.end());
    std::vector<double> height(probes.size(), 0.), low(probes.size(), 0.);
    for (size_t i = 0; i < crossings.size();) {
        size_t j = i + 1;
        while (j < crossings.size() && crossings[j].first == crossings[i].first) ++j;
        if (j - i >= 2) {
            height[crossings[i].first] = crossings[i + 1].second - crossings[i].second;
            low[crossings[i].first]    = crossings[i].second;
        }
        i = j;
    }
    // A neck beside a vertex separates the samples on either side of it.
    std::vector<bool> neck_after(samples, false);
    for (size_t i = samples; i < probes.size(); ++i) {
        const double u = (probes[i] - probes.front()) / step;
        if (height[i] < neck && u >= 0. && u < double(samples - 1))
            neck_after[size_t(u)] = true;
    }

    std::vector<Cell> cells;
    Cell cell;
    for (size_t s = 0; s < samples; ++s) {
        if (!cell.height.empty() && (height[s] < neck || neck_after[s - 1])) {
            if (cell.height.size() >= 2) cells.push_back(std::move(cell));
            cell = Cell();
        }
        if (height[s] >= neck) {
            if (cell.height.empty())
                cell.x_first = probes[s];
            cell.height.push_back(height[s]);
            cell.low.push_back(low[s]);
        }
    }
    if (cell.height.size() >= 2) cells.push_back(std::move(cell));

    for (Cell &c : cells) {
        c.step = step;
        const size_t top = size_t(std::max_element(c.height.begin(), c.height.end()) - c.height.begin());
        c.thickest = c.height[top];
        // Centre of the plateau around the thickest sample: a flat-topped
        // section would otherwise move its maximum from layer to layer.
        size_t lo = top, hi = top;
        while (lo > 0 && c.height[lo - 1] >= 0.98 * c.thickest) --lo;
        while (hi + 1 < c.height.size() && c.height[hi + 1] >= 0.98 * c.thickest) ++hi;
        c.ridge = c.x_first + 0.5 * double(lo + hi) * step;
        c.panel.assign(c.height.size(), 0.);
        for (size_t k = 1; k < c.height.size(); ++k)
            c.panel[k] = c.panel[k - 1] +
                         0.5 * step * (std::sqrt(c.height[k - 1] / c.thickest) + std::sqrt(c.height[k] / c.thickest));
    }
    return cells;
}

// The holes of one layer's section in the rotated frame, such as rod tunnels.
struct SectionHoles {
    Polygons                 polygons;
    std::vector<BoundingBox> bounds;
    // Whether a tie from the wall below fits under each hole, joining it to both
    // skins: see add_layout().
    std::vector<bool>        tied;

    // mm from the wall at `low` up to the first hole above it at x, or infinity.
    double room_above(double x, double low) const
    {
        const coord_t sx = coord_t(std::llround(scale_(x)));
        const double  sy = scale_(low);
        double        first = std::numeric_limits<double>::infinity();
        for (size_t h = 0; h < polygons.size(); ++h) {
            if (sx < bounds[h].min.x() || sx > bounds[h].max.x()) continue;
            const Points &points = polygons[h].points;
            for (size_t i = 0; i < points.size(); ++i) {
                const Point &a = points[i], &b = points[(i + 1) % points.size()];
                if ((a.x() <= sx && sx < b.x()) || (b.x() <= sx && sx < a.x())) {
                    const double y = a.y() + double(sx - a.x()) / double(b.x() - a.x()) * double(b.y() - a.y());
                    if (y > sy) first = std::min(first, y - sy);
                }
            }
        }
        return unscale<double>(first);
    }
    // mm from x to the axis of the closest hole's connector, less its half width.
    double distance_to_rod(double x, bool tied_only = false) const
    {
        double closest = std::numeric_limits<double>::infinity();
        for (size_t h = 0; h < bounds.size(); ++h) {
            if (tied_only && !tied[h]) continue;
            const BoundingBox &box = bounds[h];
            const double axis = unscale<double>(box.min.x() + (box.max.x() - box.min.x()) / 2);
            closest = std::min(closest, std::abs(x - axis) - 0.5 * unscale<double>(box.max.x() - box.min.x()));
        }
        return closest;
    }
};

// A tie fits under a hole at least this many line widths above the wall below
// it: half a width for each wall, about one width for the bonded tip and two for
// the tie itself (see min_tie_widths).
constexpr double tie_gap_widths = 4.;

// Replace outliers along Z by the median of their neighbourhood: +-half_window
// mm, shifted inward at the ends of the run so it always spans the full width.
// A value is an outlier when it is further from that median than three scaled
// median absolute deviations, and than `tolerance`. Other values are kept, so a
// feature shorter than half the window, such as a root rib diverting the
// thickest station, is removed while steady trends pass unchanged up to both
// ends of the run.
std::vector<double> reject_outliers(const std::vector<double> &z, const std::vector<double> &values,
                                    double half_window, double tolerance)
{
    std::vector<double> result(values.size()), window, deviations;
    for (size_t i = 0; i < values.size(); ++i) {
        double from = z[i] - half_window, to = z[i] + half_window;
        if (from < z.front()) {
            to += z.front() - from;
            from = z.front();
        }
        if (to > z.back()) {
            from = std::max(z.front(), from - (to - z.back()));
            to   = z.back();
        }
        window.clear();
        for (size_t j = size_t(std::lower_bound(z.begin(), z.end(), from) - z.begin()); j < z.size() && z[j] <= to; ++j)
            window.push_back(values[j]);
        auto middle = window.begin() + window.size() / 2;
        std::nth_element(window.begin(), middle, window.end());
        const double median = *middle;
        deviations.clear();
        for (double value : window) deviations.push_back(std::abs(value - median));
        middle = deviations.begin() + deviations.size() / 2;
        std::nth_element(deviations.begin(), middle, deviations.end());
        const double threshold = std::max(tolerance, 3. * 1.4826 * *middle);
        result[i] = std::abs(values[i] - median) > threshold ? median : values[i];
    }
    return result;
}

// Limit the shift between successive layers to their distance times max_slope.
// Averaging a forward and a backward pass shares the deviation before and after
// a turn too sharp to print; both passes are feasible, and so is their average.
void limit_slope(const std::vector<double> &z, std::vector<double> &x, double max_slope)
{
    std::vector<double> forward = x, backward = x;
    for (size_t i = 1; i < x.size(); ++i) {
        const double reach = std::max(0., z[i] - z[i - 1]) * max_slope;
        forward[i] = std::clamp(forward[i], forward[i - 1] - reach, forward[i - 1] + reach);
    }
    for (size_t i = x.size(); i-- > 1;) {
        const double reach = std::max(0., z[i] - z[i - 1]) * max_slope;
        backward[i - 1] = std::clamp(backward[i - 1], backward[i] - reach, backward[i] + reach);
    }
    for (size_t i = 0; i < x.size(); ++i)
        x[i] = 0.5 * (forward[i] + backward[i]);
}

// Gaussian smoothing along Z. Beyond its ends, the run continues as its point
// reflection about them: the ends keep their place, turns are rounded right up
// to them, and a steady trend or a tilt limit passes unchanged.
std::vector<double> smooth(const std::vector<double> &z, const std::vector<double> &x, double sigma)
{
    std::vector<double> result = x;
    const double reach = 3. * sigma;
    for (size_t i = 0; i < x.size(); ++i) {
        double sum = 0., weights = 0.;
        auto add = [&](double at, double value) {
            const double u = (at - z[i]) / sigma, weight = std::exp(-0.5 * u * u);
            sum += weight * value;
            weights += weight;
        };
        for (size_t j = size_t(std::lower_bound(z.begin(), z.end(), z[i] - reach) - z.begin());
             j < z.size() && z[j] <= z[i] + reach; ++j)
            add(z[j], x[j]);
        for (size_t j = 1; j < z.size() && 2. * z.front() - z[j] >= z[i] - reach; ++j)
            add(2. * z.front() - z[j], 2. * x.front() - x[j]);
        for (size_t j = z.size() - 1; j-- > 0 && 2. * z.back() - z[j] <= z[i] + reach;)
            add(2. * z.back() - z[j], 2. * x.back() - x[j]);
        result[i] = sum / weights;
    }
    return result;
}

// Clamp into [lo, hi], rounding the corners over about `knee` so that a station
// reaching a bound turns gently instead of kinking.
double soft_clamp(double value, double lo, double hi, double knee)
{
    if (hi <= lo) return 0.5 * (lo + hi);
    auto softplus = [knee](double u) {
        return u > 0. ? u + knee * std::log1p(std::exp(-u / knee)) : knee * std::log1p(std::exp(u / knee));
    };
    return std::clamp(value - softplus(value - hi) + softplus(lo - value), lo, hi);
}

// Stations ignore features of the section shorter than this half window of Z.
constexpr double plan_smoothing_mm = 8.;
// Standard deviation along Z of the rounding of turns.
constexpr double plan_rounding_mm = 3.;
// Shorter stretches of a stiffener along Z are not worth printing.
constexpr double plan_min_run_mm = 5.;

// Outliers replaced, the tilt limited and the turns rounded: a station along Z
// that printable stiffeners can follow smoothly.
std::vector<double> follow(const std::vector<double> &z, const std::vector<double> &x, double tolerance, double max_slope)
{
    std::vector<double> result = reject_outliers(z, x, plan_smoothing_mm, tolerance);
    limit_slope(z, result, max_slope);
    result = smooth(z, result, plan_rounding_mm);
    limit_slope(z, result, max_slope);
    return result;
}

// Lightening holes, in line widths unless noted. Each stub beside a hole reaches
// at least this far from its wall, a quarter width more than the shortest fin
// that is built as a stub, or this fraction of the web height.
constexpr double hole_flange_widths   = min_fin_widths + 0.25;
constexpr double hole_flange_fraction = 0.1;
// Smallest hole worth cutting, across the web between the stub tips.
constexpr double hole_min_size_widths = 3.;
// Along Z: shortest hole, solid length between holes, and solid length at the
// ends of a stiffener and on either side of a crossing.
constexpr double hole_min_length_widths = 7.;
constexpr double hole_post_widths       = 5.;
constexpr double hole_margin_widths     = 1.;
// A stiffener stays solid where another one, or a hole of the section, is
// closer than this: at crossings, and where its fins may end at a hole.
constexpr double hole_node_widths = 5.;
// Longest hole, in spacings.
constexpr double hole_max_length_spacings = 1.;

// One stiffener along Z, over successive layers of a part.
struct PlannedPath {
    int                  priority = 0;
    std::vector<size_t>  layers;     // section indices
    std::vector<double>  x;          // mm
    std::vector<const Cell *> cells;
    // A rod stands in for the stiffener on these layers.
    std::vector<bool>    stand_in;
    // Lightening hole on each layer, as the Y of the tips of the stubs beside it
    // (mm); none unless first < second.
    std::vector<std::pair<double, double>> holes;
};

// Cut lightening holes into a planned stiffener between its crossings with
// others. On every layer of a hole, one stub rises from the wall below and one
// hangs from the wall above; the hole is centred on the web and shaped like an
// egg: elliptical, with the stubs only as short as their flanges at its widest,
// rounded at its bottom, where the stubs may shorten as fast as they like, and
// closing at 45 degrees at its top so that each layer of a stub is supported by
// the one below. Posts split long holes.
void cut_lightening_holes(PlannedPath &path, size_t index, const std::vector<std::vector<std::pair<double, size_t>>> &built,
                          const std::vector<SectionHoles> &section_holes, const std::vector<double> &z,
                          double width, double spacing)
{
    const size_t n = path.layers.size();
    path.holes.assign(n, {0., 0.});
    std::vector<double> zs(n), middle(n), widest(n);
    std::vector<bool>   solid(n, false);
    for (size_t m = 0; m < n; ++m) {
        const size_t i = path.layers[m];
        const double x = path.x[m], room = path.cells[m]->height_at(x);
        zs[m] = z[i];
        // Between the centre lines of both skins.
        const double web    = room - width;
        const double flange = std::max(hole_flange_widths * width, hole_flange_fraction * web);
        middle[m] = path.cells[m]->low_at(x) + 0.5 * room;
        widest[m] = 0.5 * web - flange;
        solid[m]  = path.stand_in[m] || 2. * widest[m] - width < hole_min_size_widths * width ||
                    section_holes[i].distance_to_rod(x) < hole_node_widths * width ||
                    std::any_of(built[i].begin(), built[i].end(), [&](const std::pair<double, size_t> &other) {
                        return other.second != index && std::abs(other.first - x) < hole_node_widths * width;
                    });
    }
    // Solid margins around every node and at both ends.
    const double margin = hole_margin_widths * width;
    std::vector<bool> keep = solid;
    for (size_t m = 0; m < n; ++m) {
        if (zs[m] - zs.front() < margin || zs.back() - zs[m] < margin) {
            keep[m] = true;
            continue;
        }
        if (!solid[m]) continue;
        for (size_t k = m; k-- > 0 && zs[m] - zs[k] <= margin;) keep[k] = true;
        for (size_t k = m + 1; k < n && zs[k] - zs[m] <= margin; ++k) keep[k] = true;
    }
    const double post = hole_post_widths * width, longest = std::max(hole_max_length_spacings * spacing, post);
    for (size_t m = 0; m < n;) {
        if (keep[m]) {
            ++m;
            continue;
        }
        size_t end = m;
        while (end + 1 < n && !keep[end + 1]) ++end;
        // Split into equal holes no longer than `longest`, with posts between them.
        const double length = zs[end] - zs[m];
        const int    count  = std::max(1, int(std::ceil((length + post) / (longest + post) - 1e-9)));
        const double each   = (length - double(count - 1) * post) / double(count);
        for (int h = 0; h < count; ++h) {
            const double from = zs[m] + double(h) * (each + post), to = from + each;
            std::vector<size_t> run;
            for (size_t k = m; k <= end; ++k)
                if (zs[k] >= from - EPSILON && zs[k] <= to + EPSILON) run.push_back(k);
            if (run.size() < 2 || zs[run.back()] - zs[run.front()] < hole_min_length_widths * width) continue;
            // An ellipse along the run, as wide as the flanges allow in its
            // middle. It starts and ends two widths across, where the stub tips
            // would fuse anyway.
            const double centre = 0.5 * (zs[run.front()] + zs[run.back()]);
            const double reach  = 0.5 * (zs[run.back()] - zs[run.front()]);
            std::vector<double> bottom(run.size()), top(run.size());
            for (size_t k = 0; k < run.size(); ++k) {
                const size_t r = run[k];
                const double t = (zs[r] - centre) / reach;
                const double half = width + std::max(0., widest[r] - width) * std::sqrt(std::max(0., 1. - t * t));
                bottom[k] = middle[r] - half;
                top[k]    = middle[r] + half;
            }
            // Each stub grows by at most one layer height per layer, also where
            // the web narrows or moves: the top of the hole closes at 45 degrees.
            for (size_t k = run.size() - 1; k-- > 0;) {
                const double rise = zs[run[k + 1]] - zs[run[k]];
                bottom[k] = std::max(bottom[k], bottom[k + 1] - rise);
                top[k]    = std::min(top[k], top[k + 1] + rise);
            }
            double largest = 0.;
            for (size_t k = 0; k < run.size(); ++k) largest = std::max(largest, top[k] - bottom[k]);
            if (largest - width < hole_min_size_widths * width) continue;
            for (size_t k = 0; k < run.size(); ++k)
                // Stub tips closer than two widths would fuse anyway.
                if (top[k] - bottom[k] >= 2. * width)
                    path.holes[run[k]] = {bottom[k], top[k]};
        }
        m = end + 1;
    }
}

// Every layer's section split into parts, followed up through the layers.
struct Link { size_t layer; size_t cell; };
struct Parts {
    std::vector<Polygon>           contours; // rotated frame, empty where no section
    std::vector<std::vector<Cell>> cells;
    std::vector<SectionHoles>      holes;
    // Each part, as one cell on each of successive layers.
    std::vector<std::vector<Link>> tracks;
    // The thickest part, e.g. the wing in front of an elevon.
    size_t                         main_track = 0;
};

Parts find_parts(const std::vector<ExPolygon> &sections, const AutoStiffenerParams &params)
{
    // Samples a quarter line apart resolve a living hinge. Closer than two
    // lines, the walls touch.
    const double width = params.line_width_mm, step = 0.25 * width, neck = 2. * width;
    Parts parts;
    parts.contours.assign(sections.size(), Polygon());
    parts.cells.assign(sections.size(), {});
    parts.holes.assign(sections.size(), {});
    std::vector<Polygon>           &contours = parts.contours;
    std::vector<std::vector<Cell>> &cells    = parts.cells;
    std::vector<SectionHoles>      &holes    = parts.holes;
    {
        double x_origin = std::numeric_limits<double>::infinity();
        for (size_t i = 0; i < sections.size(); ++i) {
            if (sections[i].contour.points.size() < 3) continue;
            contours[i] = sections[i].contour;
            contours[i].rotate(-params.orientation_degrees * PI / 180.);
            x_origin = std::min(x_origin, unscale<double>(get_extents(contours[i]).min.x()));
            for (Polygon hole : sections[i].holes) {
                if (hole.points.size() < 3) continue;
                hole.rotate(-params.orientation_degrees * PI / 180.);
                holes[i].bounds.push_back(get_extents(hole));
                holes[i].polygons.push_back(std::move(hole));
            }
            // The lowest wall on the axis of each hole, and whether a tie reaches the hole from it.
            for (const BoundingBox &box : holes[i].bounds) {
                const coord_t axis = box.min.x() + (box.max.x() - box.min.x()) / 2;
                double low = std::numeric_limits<double>::infinity();
                const Points &points = contours[i].points;
                for (size_t k = 0; k < points.size(); ++k) {
                    const Point &a = points[k], &b = points[(k + 1) % points.size()];
                    if ((a.x() <= axis && axis < b.x()) || (b.x() <= axis && axis < a.x()))
                        low = std::min(low, a.y() + double(axis - a.x()) / double(b.x() - a.x()) * double(b.y() - a.y()));
                }
                holes[i].tied.push_back(std::isfinite(low) &&
                    holes[i].room_above(unscale<double>(axis), unscale<double>(low)) >= tie_gap_widths * width);
            }
        }
        if (!std::isfinite(x_origin)) return parts;
        // A common grid keeps the samples aligned from layer to layer.
        x_origin = std::floor(x_origin / step) * step;
        for (size_t i = 0; i < sections.size(); ++i)
            if (!contours[i].points.empty())
                cells[i] = section_cells(contours[i], x_origin, step, neck);
    }

    // Follow each cell up through the layers by its largest overlap in X. Where
    // a cell splits, e.g. where a hinge starts, the larger overlap continues it
    // and the other part starts a new track.
    std::vector<std::vector<Link>> &tracks = parts.tracks;
    std::vector<size_t> previous;
    for (size_t i = 0; i < cells.size(); ++i) {
        std::vector<size_t> current(cells[i].size(), std::numeric_limits<size_t>::max());
        if (i > 0) {
            struct Overlap { double length; size_t below, above; };
            std::vector<Overlap> overlaps;
            for (size_t a = 0; a < cells[i - 1].size(); ++a)
                for (size_t b = 0; b < cells[i].size(); ++b) {
                    const double overlap = std::min(cells[i - 1][a].x_last(), cells[i][b].x_last()) -
                                           std::max(cells[i - 1][a].x_first, cells[i][b].x_first);
                    if (overlap > 0.) overlaps.push_back({overlap, a, b});
                }
            std::stable_sort(overlaps.begin(), overlaps.end(),
                             [](const Overlap &l, const Overlap &r) { return l.length > r.length; });
            std::vector<bool> continued(cells[i - 1].size(), false);
            for (const Overlap &overlap : overlaps)
                if (!continued[overlap.below] && current[overlap.above] == std::numeric_limits<size_t>::max()) {
                    continued[overlap.below] = true;
                    current[overlap.above]   = previous[overlap.below];
                }
        }
        for (size_t c = 0; c < current.size(); ++c) {
            if (current[c] == std::numeric_limits<size_t>::max()) {
                current[c] = tracks.size();
                tracks.emplace_back();
            }
            tracks[current[c]].push_back({i, c});
        }
        previous = std::move(current);
    }
    double thickest = 0.;
    for (size_t t = 0; t < tracks.size(); ++t)
        for (const Link &link : tracks[t])
            if (cells[link.layer][link.cell].thickest > thickest) {
                thickest         = cells[link.layer][link.cell].thickest;
                parts.main_track = t;
            }
    return parts;
}

} // namespace

std::vector<std::vector<StiffenerSite>> plan_stiffeners(const std::vector<ExPolygon> &sections,
                                                        const std::vector<double> &z,
                                                        const AutoStiffenerParams &params)
{
    std::vector<std::vector<StiffenerSite>> sites(sections.size());
    const double spacing = params.spacing_mm, width = params.line_width_mm;
    const double diagonal_spacing = params.diagonal_spacing_mm;
    if (sections.size() != z.size() || !std::isfinite(spacing) || spacing < 0.1 ||
        !std::isfinite(diagonal_spacing) || diagonal_spacing < 0.1 ||
        !std::isfinite(width) || width <= 0. || !std::isfinite(params.max_tilt_degrees) ||
        params.max_tilt_degrees < 0. || params.max_tilt_degrees > 89. || !valid_orientation(params.orientation_degrees) ||
        !std::isfinite(params.diagonal_angle_degrees))
        return sites;
    for (size_t i = 0; i < z.size(); ++i)
        if (!std::isfinite(z[i]) || (i > 0 && !(z[i] > z[i - 1])))
            return sites;
    // Closer than two lines, the walls touch (see find_parts()); closer than five,
    // no fin of three line widths fits between them with its clearances.
    const double neck       = 2. * width;
    const double min_height = 5. * width;
    const double max_slope  = std::tan(params.max_tilt_degrees * PI / 180.);
    // No spanwise stiffener comes closer than this, in weighted distance, to the
    // end of its part, where the walls meet anyway. Diagonal ones cross the part
    // and run right up to its ends, e.g. the leading edge and the hinge.
    const double end_margin = 0.25 * spacing;

    const Parts parts = find_parts(sections, params);
    if (parts.tracks.empty()) return sites;
    const std::vector<std::vector<Cell>> &cells      = parts.cells;
    const std::vector<SectionHoles>      &holes      = parts.holes;
    const std::vector<std::vector<Link>> &tracks     = parts.tracks;
    const size_t                          main_track = parts.main_track;
    const bool   spanwise = params.pattern != StiffenerPattern::Diagonal;
    const bool   diagonal = params.pattern != StiffenerPattern::Spanwise;
    const double diagonal_angle = std::clamp(params.diagonal_angle_degrees, 0., params.max_tilt_degrees) * PI / 180.;

    std::vector<PlannedPath> paths;
    for (size_t t = 0; t < tracks.size(); ++t) {
        const std::vector<Link> &track = tracks[t];
        const bool main = t == main_track;
        auto cell_of = [&cells, &track](size_t j) -> const Cell & { return cells[track[j].layer][track[j].cell]; };
        std::vector<double> track_z(track.size()), ridge(track.size());
        for (size_t j = 0; j < track.size(); ++j) {
            track_z[j] = z[track[j].layer];
            ridge[j]   = cell_of(j).ridge;
        }
        ridge = reject_outliers(track_z, ridge, plan_smoothing_mm, neck);
        // The main stiffener runs along the thickest station. It is kept a quarter
        // spacing inside the main part, and half a spacing inside other parts such
        // as an elevon, where the thickest station is right behind the hinge;
        // a part shorter than that gets it in the middle. The bounds are soft, so
        // the stiffener turns smoothly where the thickest station approaches them.
        std::vector<double> main_x(track.size());
        for (size_t j = 0; j < track.size(); ++j) {
            const Cell  &cell   = cell_of(j);
            const double length = cell.length();
            const double inset  = main ? 0.25 * std::min(spacing, length) : std::min(0.5 * spacing, 0.5 * length);
            main_x[j] = cell.x_at_panel(soft_clamp(cell.panel_at(ridge[j]), inset, length - inset, 0.1 * spacing));
        }
        main_x = follow(track_z, main_x, neck, max_slope);

        // Stations of every stiffener on each layer of the track, keyed by kind:
        // (0, 0, 0) main, (1, 0, offset) spanwise at offset spacings from the main
        // one, (2, +-1, line) diagonal lines rising toward +-X.
        std::map<std::tuple<int, int, long long>, std::vector<std::pair<size_t, double>>> stations;
        for (size_t j = 0; j < track.size(); ++j) {
            const Cell  &cell   = cell_of(j);
            const double length = cell.length();
            stations[{0, 0, 0}].emplace_back(j, main_x[j]);
            if (spanwise || !main) {
                const double anchor = cell.panel_at(main_x[j]);
                const int before = int(std::floor(std::max(0., anchor - end_margin) / spacing));
                const int after  = int(std::floor(std::max(0., length - end_margin - anchor) / spacing));
                for (int offset = -before; offset <= after; ++offset)
                    if (offset != 0)
                        stations[{1, 0, offset}].emplace_back(j, cell.x_at_panel(anchor + double(offset) * spacing));
            }
        }
        if (main && diagonal) {
            // Straight lines at plus and minus the angle, the diagonal spacing apart,
            // through the start of the main stiffener, across the whole part: each
            // one ends where it runs into an end of the part, such as the leading
            // edge or the hinge, and no fin fits any more.
            const double pitch = diagonal_spacing / std::cos(diagonal_angle), shift = std::tan(diagonal_angle);
            for (int sign : {1, -1}) {
                // Vertical lines would coincide.
                if (sign < 0 && shift < 1e-3) break;
                for (size_t j = 0; j < track.size(); ++j) {
                    const Cell  &cell = cell_of(j);
                    const double lo = cell.x_first, hi = cell.x_last();
                    const double base = main_x.front() + double(sign) * (track_z[j] - track_z.front()) * shift;
                    for (long long line = (long long)std::ceil((lo - base) / pitch); double(line) * pitch + base <= hi; ++line)
                        stations[{2, sign, line}].emplace_back(j, base + double(line) * pitch);
                }
            }
        }

        for (const auto &[key, points] : stations) {
            const int kind     = std::get<0>(key);
            const int priority = kind == 0 ? main_stiffener_priority :
                                 kind == 1 ? spanwise_stiffener_priority : diagonal_stiffener_priority;
            for (size_t begin = 0; begin < points.size();) {
                // A run over successive layers of the track.
                size_t end = begin + 1;
                while (end < points.size() && points[end].first == points[end - 1].first + 1) ++end;
                std::vector<double> run_z, run_x;
                for (size_t k = begin; k < end; ++k) {
                    run_z.push_back(track_z[points[k].first]);
                    run_x.push_back(points[k].second);
                }
                // Spanwise stations follow the shape; the others are already smooth.
                if (kind == 1)
                    run_x = follow(run_z, run_x, neck, max_slope);
                // A rod tied to both skins stands in for the spanwise stiffeners near it.
                auto stand_in = [&](size_t k) {
                    return params.rod_holes && kind != 2 &&
                           holes[track[points[begin + k].first].layer].distance_to_rod(run_x[k], true) < end_margin;
                };
                // Keep the layers where the stiffener still fits, also under the
                // holes of the section, in stretches long enough to be worth printing.
                auto fits = [&](size_t k) {
                    const Cell  &cell = cell_of(points[begin + k].first);
                    const double x    = run_x[k];
                    const double lo = kind == 1 ? cell.x_at_panel(end_margin) : cell.x_first;
                    const double hi = kind == 1 ? cell.x_at_panel(cell.length() - end_margin) : cell.x_last();
                    // Along both passes of the fin: its outward one runs a line width before x.
                    if (x < lo - EPSILON || x > hi + EPSILON || x - width < cell.x_first - EPSILON ||
                        std::min(cell.height_at(x), cell.height_at(x - width)) < min_height)
                        return false;
                    const SectionHoles &section_holes = holes[track[points[begin + k].first].layer];
                    return stand_in(k) || (section_holes.room_above(x, cell.low_at(x)) >= min_height &&
                                           section_holes.room_above(x - width, cell.low_at(x - width)) >= min_height);
                };
                for (size_t k = 0; k < run_x.size();) {
                    if (!fits(k)) {
                        ++k;
                        continue;
                    }
                    size_t stop = k + 1;
                    while (stop < run_x.size() && fits(stop)) ++stop;
                    if (run_z[stop - 1] - run_z[k] >= plan_min_run_mm) {
                        PlannedPath path;
                        path.priority = priority;
                        for (size_t m = k; m < stop; ++m) {
                            path.layers.push_back(track[points[begin + m].first].layer);
                            path.x.push_back(run_x[m]);
                            path.cells.push_back(&cell_of(points[begin + m].first));
                            path.stand_in.push_back(stand_in(m));
                        }
                        paths.push_back(std::move(path));
                    }
                    k = stop;
                }
                begin = end;
            }
        }
    }

    // Every stiffener built on each layer, as (X, path), for their crossings.
    std::vector<std::vector<std::pair<double, size_t>>> built(sections.size());
    for (size_t p = 0; p < paths.size(); ++p)
        for (size_t m = 0; m < paths[p].layers.size(); ++m)
            if (!paths[p].stand_in[m])
                built[paths[p].layers[m]].emplace_back(paths[p].x[m], p);
    for (size_t p = 0; p < paths.size(); ++p) {
        PlannedPath &path = paths[p];
        // Spanwise stiffeners, including the main one, stay solid.
        if (params.lightening_holes && path.priority == diagonal_stiffener_priority)
            cut_lightening_holes(path, p, built, holes, z, width, diagonal_spacing);
        for (size_t m = 0; m < path.layers.size(); ++m) {
            if (path.stand_in[m]) continue;
            StiffenerSite site;
            site.x        = coord_t(std::llround(scale_(path.x[m])));
            site.priority = path.priority;
            if (!path.holes.empty() && path.holes[m].first < path.holes[m].second) {
                site.hole_bottom = coord_t(std::llround(scale_(path.holes[m].first)));
                site.hole_top    = coord_t(std::llround(scale_(path.holes[m].second)));
            }
            sites[path.layers[m]].push_back(site);
        }
    }
    return sites;
}

namespace {

// Servo cover, in line widths unless noted. Its stiffeners are this far apart:
// each one's two passes and a gap of three widths, which the first layer of the
// control surface above bridges.
constexpr double servo_cover_pitch_widths      = 5.;
// The band kept free of stiffeners reaches this much further than the cover's
// radius in front of the hinge, and as far above the cover.
constexpr double servo_cover_cut_margin_widths = 2.5;
// The cover's stiffeners continue this far into the control surface (mm).
constexpr double servo_cover_transition_mm     = 5.;

// Y of the walls of a polygon crossing the vertical line at x (scaled), sorted.
std::vector<double> crossings_at(const Polygon &polygon, double x)
{
    std::vector<double> crossings;
    const Points &points = polygon.points;
    for (size_t i = 0; i < points.size(); ++i) {
        const Point &a = points[i], &b = points[(i + 1) % points.size()];
        if ((a.x() <= x && x < b.x()) || (b.x() <= x && x < a.x()))
            crossings.push_back(a.y() + (x - double(a.x())) / double(b.x() - a.x()) * double(b.y() - a.y()));
    }
    std::sort(crossings.begin(), crossings.end());
    return crossings;
}

} // namespace

ServoCover plan_servo_cover(const std::vector<ExPolygon> &sections, const std::vector<double> &z,
                            const AutoStiffenerParams &params)
{
    ServoCover cover;
    cover.layers.assign(sections.size(), {});
    const double width = params.line_width_mm;
    if (sections.size() != z.size() || !std::isfinite(width) || width <= 0. || !valid_orientation(params.orientation_degrees))
        return cover;
    for (size_t i = 0; i < z.size(); ++i)
        if (!std::isfinite(z[i]) || (i > 0 && !(z[i] > z[i - 1])))
            return cover;
    const Parts parts = find_parts(sections, params);
    if (parts.tracks.empty()) return cover;
    const std::vector<std::vector<Cell>> &cells = parts.cells;
    std::vector<const Cell *> main_cell(sections.size(), nullptr);
    for (const Link &link : parts.tracks[parts.main_track])
        main_cell[link.layer] = &cells[link.layer][link.cell];

    // The hinge: the lowest layer where a control surface splits off the main
    // part, right above a cell of the main part that still spans both. Below it
    // lies the cover, much shorter along Z than its control surface; this tells
    // it from a piece pinched off near a tip, below which lies the whole wing.
    size_t top = 0, bottom = 0;
    double hinge_from = 0., hinge_to = 0.;
    int    side = 0;
    for (size_t t = 0; t < parts.tracks.size(); ++t) {
        const std::vector<Link> &track = parts.tracks[t];
        const size_t f = track.front().layer;
        if (t == parts.main_track || f == 0 || main_cell[f] == nullptr || main_cell[f - 1] == nullptr ||
            (side != 0 && f >= top))
            continue;
        const Cell &part = cells[f][track.front().cell], &wing = *main_cell[f];
        const int    s    = part.x_first > wing.x_last() ? 1 : part.x_last() < wing.x_first ? -1 : 0;
        if (s == 0) continue;
        // The neck lies between the two cells, with no other part between them.
        const double from = s > 0 ? wing.x_last() : part.x_last(), to = s > 0 ? part.x_first : wing.x_first;
        if (std::any_of(cells[f].begin(), cells[f].end(), [&](const Cell &other) {
                return &other != &part && &other != &wing && other.x_first < to && other.x_last() > from;
            }))
            continue;
        size_t lowest = f;
        while (lowest > 0 && main_cell[lowest - 1] != nullptr && main_cell[lowest - 1]->x_first < from &&
               main_cell[lowest - 1]->x_last() > to)
            --lowest;
        if (lowest == f || z[track.back().layer] - z[f] <= z[f] - z[lowest]) continue;
        top = f, bottom = lowest, hinge_from = from, hinge_to = to, side = s;
    }
    if (side == 0) return cover;

    // The hinge axis is in the middle of the thinnest stretch of the neck, which
    // may have a flat bottom, and the cover is a body turning about it: its
    // radius reaches its farthest skin.
    const Polygon &above = parts.contours[top];
    std::vector<std::pair<double, double>> necks; // (x, thickness), mm
    for (double x = hinge_from; x <= hinge_to + EPSILON; x += 0.02 * width) {
        const std::vector<double> walls = crossings_at(above, scale_(x));
        if (walls.size() >= 2) necks.emplace_back(x, unscale<double>(walls[1] - walls[0]));
    }
    if (necks.empty()) return cover;
    double thinnest = std::numeric_limits<double>::infinity(), first = 0., last = 0.;
    for (const auto &[x, thickness] : necks) thinnest = std::min(thinnest, thickness);
    first = std::numeric_limits<double>::infinity(), last = -first;
    for (const auto &[x, thickness] : necks)
        if (thickness <= thinnest + 0.05 * width) {
            first = std::min(first, x);
            last  = std::max(last, x);
        }
    const double hinge_x = 0.5 * (first + last);
    double hinge_y = 0.;
    if (const std::vector<double> walls = crossings_at(above, scale_(hinge_x)); walls.size() >= 2)
        hinge_y = unscale<double>(0.5 * (walls[0] + walls[1]));
    double radius = 0.;
    for (size_t i = bottom; i < top; ++i) {
        const std::vector<double> walls = crossings_at(parts.contours[i], scale_(hinge_x));
        if (walls.size() >= 2)
            radius = std::max({radius, hinge_y - unscale<double>(walls.front()), unscale<double>(walls.back()) - hinge_y});
    }
    cover.found     = true;
    cover.top_layer = top;
    cover.hinge_x   = hinge_x;
    cover.hinge_y   = hinge_y;
    cover.radius    = radius;
    cover.side      = side;

    // Stiffeners behind the hinge, the outward pass of the first one (a line
    // spacing before its site) a line width clear of the hinge axis.
    const double margin = servo_cover_cut_margin_widths * width, pitch = servo_cover_pitch_widths * width;
    BoundingBox extent;
    // Layers exactly at the end of the transition are left out, whatever the rounding of their Z.
    auto in_transition = [&](size_t i) { return z[i] - z[top] < servo_cover_transition_mm - EPSILON; };
    for (size_t i = bottom; i < sections.size() && in_transition(i); ++i)
        if (!parts.contours[i].points.empty()) extent.merge(get_extents(parts.contours[i]));
    const double min_x = unscale<double>(extent.min.x()), max_x = unscale<double>(extent.max.x());
    std::vector<coord_t> stations;
    for (double x = hinge_x + (side > 0 ? 2. : -1.) * width; side > 0 ? x <= max_x : x - width >= min_x; x += side * pitch)
        stations.push_back(coord_t(std::llround(scale_(x))));
    auto range = [&](double from, double to) {
        return std::pair<coord_t, coord_t>(coord_t(std::llround(scale_(std::min(from, to)))),
                                           coord_t(std::llround(scale_(std::max(from, to)))));
    };
    // The cut in front of the cover, from where its skin leaves the wing's up to the hinge.
    const double cut_front = hinge_x - side * (radius + margin), far_end = side > 0 ? max_x + 1. : min_x - 1.;
    for (size_t i = bottom; i < sections.size() && in_transition(i); ++i) {
        if (parts.contours[i].points.empty()) continue;
        ServoCoverLayer &layer = cover.layers[i];
        // Above the cover, the wing in front of the hinge keeps clear of it for the margin.
        layer.reserved.push_back(range(i < top || z[i] - z[top] < margin ? cut_front : hinge_x, far_end));
        for (coord_t x : stations) {
            StiffenerSite site;
            site.x          = x;
            site.priority   = servo_cover_priority;
            site.both_walls = true;
            layer.sites.push_back(site);
        }
    }
    return cover;
}

} // namespace Slic3r::AeroWing
