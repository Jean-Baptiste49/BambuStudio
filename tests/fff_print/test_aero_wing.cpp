#include <catch2/catch.hpp>

#include "libslic3r/AeroWing/AeroWingGenerator.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/GCode/SpiralVase.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/Tesselate.hpp"

#include <algorithm>
#include <map>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <boost/filesystem.hpp>

using namespace Slic3r;

namespace {
DynamicPrintConfig test_config()
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    // Static defaults contain generic enum vectors without serialization maps.
    // A loaded printer preset normally supplies these; this test uses defaults.
    for (const std::string &key : config.keys()) {
        ConfigOption *option = config.option(key);
        if (auto *values = dynamic_cast<ConfigOptionEnumsGeneric *>(option))
            values->keys_map = print_config_def.get(key)->enum_keys_map;
        if (auto *values = dynamic_cast<ConfigOptionEnumsGenericNullable *>(option))
            values->keys_map = print_config_def.get(key)->enum_keys_map;
    }
    return config;
}

ExtrusionLoop make_loop(const Polygon &polygon)
{
    const Flow flow(0.45f, 0.2f, 0.4f);
    ExtrusionPath path(erExternalPerimeter, flow.mm3_per_mm(), flow.width(), flow.height());
    path.polyline = polygon.split_at_first_point();
    return ExtrusionLoop(path);
}

Polygon rectangle(double width, double height)
{
    return Polygon {{0., 0.}, {scale_(width), 0.}, {scale_(width), scale_(height)}, {0., scale_(height)}};
}

void check_closed(const ExtrusionLoop &loop)
{
    REQUIRE(!loop.paths.empty());
    for (size_t i = 0; i < loop.paths.size(); ++i) {
        REQUIRE(loop.paths[i].polyline.points.size() >= 2);
        REQUIRE(loop.paths[i].last_point() == loop.paths[(i + 1) % loop.paths.size()].first_point());
        REQUIRE(loop.paths[i].mm3_per_mm > 0.);
        for (size_t j = 1; j < loop.paths[i].polyline.points.size(); ++j)
            REQUIRE(loop.paths[i].polyline.points[j - 1] != loop.paths[i].polyline.points[j]);
    }
}

// SCALING_FACTOR is 1e-5 here, so scale_(15.) == 1499999.9999999998: round
// to the nearest integer coordinate instead of truncating or comparing doubles.
coord_t scaled_mm(double mm)
{
    return coord_t(std::llround(scale_(mm)));
}

// A fin has 17 points: it leaves the skin, crosses to its outward pass one
// line spacing before its root and one width above it, rounds its tip and
// returns along a straight segment one width long into its root. In any
// orientation, this tells it from a stretch of skin that has 17 points too.
bool is_fin(const ExtrusionPath &path)
{
    const Points &points = path.polyline.points;
    if (points.size() != 17) return false;
    const double spacing = Flow::rounded_rectangle_extrusion_spacing(path.width, path.height);
    auto distance = [](const Point &a, const Point &b) { return unscale<double>((a - b).cast<double>().norm()); };
    return std::abs(distance(points[15], points[16]) - path.width) < 0.01 &&
           std::abs(distance(points[1], points[16]) - std::hypot(spacing, path.width)) < 0.01;
}

const ExtrusionPath &last_fin(const ExtrusionLoop &loop)
{
    const auto fin = std::find_if(loop.paths.rbegin(), loop.paths.rend(), is_fin);
    REQUIRE(fin != loop.paths.rend());
    return *fin;
}

// A NACA 00xx section with a closed trailing edge: chord along +X from le_x,
// thickness (a fraction of the chord) along Y, counter-clockwise.
Polygon naca_section(double le_x, double chord, double thickness, int samples = 60)
{
    auto half = [thickness](double x) {
        return 5. * thickness * (0.2969 * std::sqrt(x) - 0.1260 * x - 0.3516 * x * x + 0.2843 * x * x * x - 0.1036 * x * x * x * x);
    };
    Points points;
    // Upper surface from the trailing edge to the leading edge, then the lower one back.
    for (int i = 0; i <= samples; ++i) {
        const double x = 0.5 * (1. + std::cos(PI * i / samples));
        points.emplace_back(scale_(le_x + chord * x), scale_(chord * half(x)));
    }
    for (int i = samples - 1; i > 0; --i) {
        const double x = 0.5 * (1. + std::cos(PI * i / samples));
        points.emplace_back(scale_(le_x + chord * x), -scale_(chord * half(x)));
    }
    return Polygon(std::move(points));
}

// Least room for a fin rooted on the lowest wall, from that wall to the next one
// above it, along both of its passes: from a line width before x up to x (mm).
double fin_room(const Polygon &contour, double x, double width)
{
    double room = std::numeric_limits<double>::infinity();
    for (double at = x - width; at <= x + 1e-9; at += 0.02) {
        std::vector<double> ys;
        for (size_t i = 0; i < contour.points.size(); ++i) {
            const Vec2d a = unscaled(contour.points[i]), b = unscaled(contour.points[(i + 1) % contour.points.size()]);
            if ((a.x() <= at && at < b.x()) || (b.x() <= at && at < a.x()))
                ys.push_back(a.y() + (at - a.x()) / (b.x() - a.x()) * (b.y() - a.y()));
        }
        std::sort(ys.begin(), ys.end());
        room = std::min(room, ys.size() >= 2 ? ys[1] - ys[0] : 0.);
    }
    return room;
}

std::vector<const ExtrusionPath *> fins_of(const ExtrusionLoop &loop)
{
    std::vector<const ExtrusionPath *> fins;
    for (const ExtrusionPath &path : loop.paths)
        if (is_fin(path)) fins.push_back(&path);
    return fins;
}

// Distance from the rounded tip of a fin (points 2 to 14) to a polygon.
double tip_clearance(const ExtrusionPath &fin, const Polygon &polygon)
{
    double closest = std::numeric_limits<double>::infinity();
    for (size_t i = 2; i + 2 < fin.polyline.points.size(); ++i)
        for (const Line &line : polygon.lines())
            closest = std::min(closest, line.distance_to(fin.polyline.points[i]));
    return unscale<double>(closest);
}

// A straight tapered and swept wing, lofted between two NACA sections.
TriangleMesh make_wing(double root_chord, double tip_chord, double span, double sweep, double thickness)
{
    const Polygon root = naca_section(0., root_chord, thickness), tip = naca_section(sweep * span, tip_chord, thickness);
    const int n = int(root.points.size());
    indexed_triangle_set its;
    for (const Polygon *section : {&root, &tip})
        for (const Point &point : section->points)
            its.vertices.emplace_back(unscale<float>(point.x()), unscale<float>(point.y()), section == &root ? 0.f : float(span));
    its.vertices.emplace_back(float(0.3 * root_chord), 0.f, 0.f);
    its.vertices.emplace_back(float(sweep * span + 0.3 * tip_chord), 0.f, float(span));
    for (int i = 0; i < n; ++i) {
        const int j = (i + 1) % n;
        its.indices.emplace_back(i, j, n + j);
        its.indices.emplace_back(i, n + j, n + i);
        its.indices.emplace_back(2 * n, j, i);
        its.indices.emplace_back(2 * n + 1, n + i, n + j);
    }
    return TriangleMesh(std::move(its));
}
}

TEST_CASE("AeroWing enters the fin directly from the preceding exterior vertex", "[AeroWing]")
{
    Polygon polygon = rectangle(30, 20);
    SECTION("counter-clockwise") {}
    SECTION("clockwise") { polygon.reverse(); }
    SECTION("circular section") {
        Points points;
        for (int i = 0; i < 120; ++i) {
            const double angle = 2. * PI * i / 120.;
            points.emplace_back(scale_(15. + 15. * std::cos(angle)), scale_(15. + 15. * std::sin(angle)));
        }
        polygon = Polygon(std::move(points));
    }
    ExtrusionLoop loop = make_loop(polygon);
    const double skin_length = loop.length();
    REQUIRE(AeroWing::add_stiffener(loop));
    check_closed(loop);
    REQUIRE(loop.loop_role() & elrAeroWing);
    REQUIRE(loop.length() > skin_length + scale_(15.));
    const ExtrusionPath &fin = last_fin(loop);
    const double preserved_length = loop.length() - fin.length();
    const Point &entry = fin.first_point();
    REQUIRE(entry != loop.first_point());
    REQUIRE(preserved_length + (entry - fin.last_point()).cast<double>().norm() == Approx(skin_length));
    REQUIRE(fin.polyline.points[1] != fin.last_point());
    polygon.make_counter_clockwise();
    REQUIRE(diff_pl(fin.polyline, offset(polygon, 2.f)).empty());
    REQUIRE_FALSE(AeroWing::add_stiffener(loop));
}

TEST_CASE("AeroWing tilts around Y by shifting the fin with height", "[AeroWing]")
{
    const Polygon polygon = rectangle(100, 20);
    ExtrusionLoop loop = make_loop(polygon);
    const double angle = GENERATE(-30., 0., 30.);
    const double height = GENERATE(0., 5., 10.);
    REQUIRE(AeroWing::add_stiffener(loop, angle, height));
    check_closed(loop);
    const Points &fin = last_fin(loop).polyline.points;
    REQUIRE(unscale<double>(fin.back().x()) == Approx(50. + height * std::tan(angle * PI / 180.)).margin(1e-6));
    REQUIRE(fin.back().y() == 0);
    REQUIRE(diff_pl(last_fin(loop).polyline, offset(polygon, 2.f)).empty());
    // Each layer's return pass stays parallel to Y; only its X position changes.
    const Vec2d direction = (fin[fin.size() - 3] - fin[fin.size() - 2]).cast<double>().normalized();
    REQUIRE(direction.x() == Approx(0.).margin(1e-5));
    REQUIRE(direction.y() == Approx(1.).margin(1e-5));
    if (angle == 0. || height == 0.) {
        ExtrusionLoop default_loop = make_loop(polygon);
        REQUIRE(AeroWing::add_stiffener(default_loop));
        REQUIRE(last_fin(default_loop).polyline.points == fin);
    }
}

TEST_CASE("AeroWing leaves the perimeter unchanged when the tilted axis misses the section", "[AeroWing]")
{
    ExtrusionLoop loop = make_loop(rectangle(30, 20));
    const ExtrusionLoop original = loop;
    const double angle = GENERATE(-45., 45.);
    const double height = GENERATE(15., 20., 100.);
    REQUIRE(AeroWing::add_stiffener(loop, angle, height));
    REQUIRE(loop.loop_role() == original.loop_role());
    REQUIRE(loop.paths.size() == original.paths.size());
    for (size_t i = 0; i < loop.paths.size(); ++i) {
        REQUIRE(loop.paths[i].polyline.points == original.paths[i].polyline.points);
        REQUIRE(loop.paths[i].role() == original.paths[i].role());
        REQUIRE(loop.paths[i].width == original.paths[i].width);
        REQUIRE(loop.paths[i].height == original.paths[i].height);
        REQUIRE(loop.paths[i].mm3_per_mm == original.paths[i].mm3_per_mm);
    }
    check_closed(loop);
}

TEST_CASE("AeroWing covers a section with evenly spaced fins in one closed loop", "[AeroWing]")
{
    Polygon polygon = rectangle(100, 20);
    bool segmented = false;
    SECTION("counter-clockwise") {}
    SECTION("clockwise") { polygon.reverse(); }
    SECTION("segmented perimeter") { segmented = true; }
    ExtrusionLoop loop = make_loop(polygon);
    if (segmented) {
        const ExtrusionPath prototype = loop.paths.front();
        loop.paths.clear();
        for (size_t i = 0; i < polygon.points.size(); ++i) {
            ExtrusionPath path = prototype;
            path.polyline = Polyline {polygon.points[i], polygon.points[(i + 1) % polygon.points.size()]};
            path.mm3_per_mm *= 1. + 0.1 * i;
            loop.paths.push_back(std::move(path));
        }
    }
    REQUIRE(AeroWing::add_stiffeners(loop, 20., 0., 0., scale_(50.)));
    REQUIRE(loop.loop_role() & elrAeroWing);
    check_closed(loop);
    std::vector<coord_t> roots;
    polygon.make_counter_clockwise();
    for (const ExtrusionPath &path : loop.paths) {
        // On this rectangle only the rounded fins have this many vertices.
        if (path.polyline.points.size() < 17) continue;
        roots.push_back(path.last_point().x());
        REQUIRE(diff_pl(path.polyline, offset(polygon, 2.f)).empty());
    }
    std::sort(roots.begin(), roots.end());
    REQUIRE(roots.size() == 5);
    for (size_t i = 0; i < roots.size(); ++i)
        REQUIRE(unscale<double>(roots[i]) == Approx(10. + 20. * i));
}

TEST_CASE("AeroWing keeps covering upper layers after the central tilted fin leaves", "[AeroWing]")
{
    const double angle = GENERATE(-30., 30.);
    const double height = GENERATE(0., 100., 105.);
    ExtrusionLoop loop = make_loop(rectangle(100, 20));
    REQUIRE(AeroWing::add_stiffeners(loop, 20., angle, height, scale_(50.)));
    check_closed(loop);
    std::vector<double> roots;
    for (const ExtrusionPath &path : loop.paths)
        if (path.polyline.points.size() >= 17)
            roots.push_back(unscale<double>(path.last_point().x()));
    std::sort(roots.begin(), roots.end());
    REQUIRE(roots.size() == 5);
    REQUIRE(roots.front() < 20.);
    REQUIRE(roots.back() > 80.);
    for (size_t i = 0; i < roots.size(); ++i) {
        const double grid_index = (roots[i] - 50. - height * std::tan(angle * PI / 180.)) / 20.;
        REQUIRE(grid_index == Approx(std::round(grid_index)).margin(1e-6));
        if (i > 0) REQUIRE(roots[i] - roots[i - 1] == Approx(20.).margin(1e-6));
    }
}

TEST_CASE("AeroWing combines independent grids without duplicate fins", "[AeroWing]")
{
    const double height = GENERATE(0., 5., 100.);
    const bool clockwise = GENERATE(false, true);
    const bool swap_grids = GENERATE(false, true);
    Polygon polygon = rectangle(100, 20);
    if (clockwise) polygon.reverse();
    ExtrusionLoop loop = make_loop(polygon);
    std::vector<AeroWing::StiffenerGrid> grids {{20., 45.}, {30., -45.}};
    if (swap_grids) std::reverse(grids.begin(), grids.end());
    REQUIRE(AeroWing::add_stiffeners(loop, grids, height, scale_(50.)));
    check_closed(loop);
    std::vector<double> roots;
    polygon.make_counter_clockwise();
    for (const ExtrusionPath &path : loop.paths) {
        if (path.polyline.points.size() < 17) continue;
        roots.push_back(unscale<double>(path.last_point().x()));
        REQUIRE(diff_pl(path.polyline, offset(polygon, 2.f)).empty());
    }
    std::sort(roots.begin(), roots.end());
    const std::vector<double> expected = height == 0. ? std::vector<double>{10., 20., 30., 50., 70., 80., 90.} :
                                        height == 5. ? std::vector<double>{15., 35., 45., 55., 75., 95.} :
                                                       std::vector<double>{10., 30., 40., 50., 70., 90.};
    REQUIRE(roots.size() == expected.size());
    for (size_t i = 0; i < roots.size(); ++i)
        REQUIRE(roots[i] == Approx(expected[i]).margin(2e-6));
}

TEST_CASE("AeroWing keeps clearance between nearly coincident grids", "[AeroWing]")
{
    const bool clockwise = GENERATE(false, true);
    Polygon polygon = rectangle(100, 20);
    if (clockwise) polygon.reverse();
    ExtrusionLoop loop = make_loop(polygon);
    const std::vector<AeroWing::StiffenerGrid> grids {{20., 0.}, {20., 45.}};
    REQUIRE(AeroWing::add_stiffeners(loop, grids, 0.2, scale_(50.)));
    check_closed(loop);
    Polygons occupied;
    size_t fins = 0;
    for (const ExtrusionPath &path : loop.paths) {
        if (path.polyline.points.size() < 17) continue;
        REQUIRE(intersection_pl(path.polyline, occupied).empty());
        const Polygons clearance = offset(Polylines {path.polyline}, float(scale_(path.width)));
        occupied.insert(occupied.end(), clearance.begin(), clearance.end());
        ++fins;
    }
    REQUIRE(fins == 5);
}

TEST_CASE("AeroWing rejects an invalid second grid without changing the perimeter", "[AeroWing]")
{
    ExtrusionLoop loop = make_loop(rectangle(100, 20));
    const ExtrusionLoop original = loop;
    std::vector<AeroWing::StiffenerGrid> grids {{20., 0.}, {30., 45.}};
    SECTION("invalid spacing") { grids.back().spacing_mm = 0.; }
    SECTION("invalid angle") { grids.back().angle_degrees = 90.; }
    REQUIRE_FALSE(AeroWing::add_stiffeners(loop, grids));
    REQUIRE(loop.loop_role() == original.loop_role());
    REQUIRE(loop.paths.size() == original.paths.size());
    REQUIRE(loop.paths.front().polyline.points == original.paths.front().polyline.points);
}

TEST_CASE("AeroWing retains fins across small concave skin variations", "[AeroWing]")
{
    const double bump = GENERATE(0., 0.04, 0.08);
    const bool clockwise = GENERATE(false, true);
    const bool segmented = GENERATE(false, true);
    // The middle layer's tiny inward bump used to make the straight connection
    // from the last retained vertex to root leave the skin and drop the fin.
    Polygon polygon {{0., 0.}, {scale_(14.2), 0.}, {scale_(14.8), scale_(bump)},
                     {scale_(15.), 0.}, {scale_(30.), 0.},
                     {scale_(30.), scale_(20.)}, {0., scale_(20.)}};
    if (clockwise) polygon.reverse();
    ExtrusionLoop loop = make_loop(polygon);
    if (segmented) {
        const ExtrusionPath prototype = loop.paths.front();
        loop.paths.clear();
        for (size_t i = 0; i < polygon.points.size(); ++i) {
            ExtrusionPath path = prototype;
            path.polyline = Polyline {polygon.points[i], polygon.points[(i + 1) % polygon.points.size()]};
            loop.paths.push_back(std::move(path));
        }
    }
    REQUIRE(AeroWing::add_stiffeners(loop, 10., 0., 0., scaled_mm(15.)));
    check_closed(loop);
    polygon.make_counter_clockwise();
    std::vector<coord_t> roots;
    for (const ExtrusionPath &path : loop.paths) {
        if (path.polyline.points.size() < 17) continue;
        roots.push_back(path.last_point().x());
        REQUIRE(diff_pl(path.polyline, offset(polygon, 2.f)).empty());
        const double entry_distance = (path.first_point() - path.last_point()).cast<double>().norm();
        const double spacing = scale_(Flow::rounded_rectangle_extrusion_spacing(path.width, path.height));
        REQUIRE(entry_distance == Approx(spacing).margin(2.));
    }
    std::sort(roots.begin(), roots.end());
    REQUIRE(roots.size() == 3);
    REQUIRE(roots[1] == scaled_mm(15.));
}

TEST_CASE("AeroWing leaves a section intact when none of the repeated fins fit", "[AeroWing]")
{
    ExtrusionLoop loop = make_loop(rectangle(100, 0.8));
    const ExtrusionLoop original = loop;
    REQUIRE(AeroWing::add_stiffeners(loop, 20.));
    REQUIRE(loop.loop_role() == original.loop_role());
    REQUIRE(loop.paths.size() == original.paths.size());
    REQUIRE(loop.paths.front().polyline.points == original.paths.front().polyline.points);
    REQUIRE(loop.total_volume() == original.total_volume());
}

TEST_CASE("AeroWing continues placing fins after one has insufficient clearance", "[AeroWing]")
{
    const Polygon polygon {{0., 0.}, {scale_(100.), 0.},
                           {scale_(100.), scale_(20.)}, {0., scale_(0.5)}};
    ExtrusionLoop loop = make_loop(polygon);
    REQUIRE(AeroWing::add_stiffeners(loop, 20., 0., 0., scale_(1.)));
    check_closed(loop);
    std::vector<coord_t> roots;
    for (const ExtrusionPath &path : loop.paths) {
        if (path.polyline.points.size() < 17) continue;
        roots.push_back(path.last_point().x());
        REQUIRE(diff_pl(path.polyline, offset(polygon, 2.f)).empty());
    }
    std::sort(roots.begin(), roots.end());
    REQUIRE(roots.size() == 4);
    for (size_t i = 0; i < roots.size(); ++i)
        REQUIRE(unscale<double>(roots[i]) == Approx(21. + 20. * i));
}

TEST_CASE("AeroWing retains a segmented skin's flow and connectivity", "[AeroWing]")
{
    const Polygon polygon = rectangle(30, 20);
    ExtrusionLoop loop = make_loop(polygon);
    const ExtrusionPath prototype = loop.paths.front();
    loop.paths.clear();
    for (size_t i = 0; i < polygon.points.size(); ++i) {
        ExtrusionPath path = prototype;
        path.polyline = Polyline {polygon.points[i], polygon.points[(i + 1) % polygon.points.size()]};
        path.mm3_per_mm *= 1. + 0.1 * i;
        loop.paths.push_back(path);
    }
    const double skin_volume = loop.total_volume();
    REQUIRE(AeroWing::add_stiffener(loop));
    check_closed(loop);
    const ExtrusionPath &fin = last_fin(loop);
    const double removed_volume = unscale<double>((fin.first_point() - fin.last_point()).cast<double>().norm()) * prototype.mm3_per_mm;
    REQUIRE(loop.total_volume() - fin.total_volume() + removed_volume == Approx(skin_volume));
}

TEST_CASE("AeroWing rejects unsupported geometry without changing its loop", "[AeroWing]")
{
    ExtrusionLoop loop = make_loop(rectangle(30, 20));
    SECTION("hole perimeter") { loop.set_loop_role(elrPerimeterHole); }
    SECTION("disconnected paths") { loop.paths.front().polyline.points.pop_back(); }
    SECTION("empty path") { loop.paths.emplace_back(erExternalPerimeter); }
    const double length = loop.length();
    REQUIRE_FALSE(AeroWing::add_stiffener(loop));
    REQUIRE(loop.length() == length);
    REQUIRE_FALSE(loop.loop_role() & elrAeroWing);
}

TEST_CASE("AeroWing preserves the original perimeter when there is insufficient room", "[AeroWing]")
{
    ExtrusionLoop loop = make_loop(rectangle(30, 0.8));
    SECTION("too short for the tip") {}
    SECTION("too narrow for the adjacent passes") { loop = make_loop(rectangle(0.3, 20)); }
    SECTION("concave section whose fin would leave the skin") {
        // A narrow neck on the centre line is too small for the round trip.
        loop = make_loop(Polygon {{0., 0.}, {scale_(30), 0.}, {scale_(30), scale_(1)},
            {scale_(15.1), scale_(1)}, {scale_(15.1), scale_(20)}, {scale_(14.9), scale_(20)},
            {scale_(14.9), scale_(1)}, {0., scale_(1)}});
    }
    const ExtrusionLoop original = loop;
    REQUIRE(AeroWing::add_stiffener(loop));
    REQUIRE(loop.loop_role() == original.loop_role());
    REQUIRE(loop.paths.size() == original.paths.size());
    for (size_t i = 0; i < loop.paths.size(); ++i) {
        REQUIRE(loop.paths[i].polyline.points == original.paths[i].polyline.points);
        REQUIRE(loop.paths[i].role() == original.paths[i].role());
        REQUIRE(loop.paths[i].width == original.paths[i].width);
        REQUIRE(loop.paths[i].height == original.paths[i].height);
        REQUIRE(loop.paths[i].mm3_per_mm == original.paths[i].mm3_per_mm);
    }
    check_closed(loop);
}

TEST_CASE("AeroWing joins hole contours once and chains holes aligned along Y", "[AeroWing]")
{
    ExtrusionLoop outer = make_loop(rectangle(60, 40));
    std::vector<ExtrusionLoop> holes;
    auto add_hole = [&](double x, double y) {
        Polygon polygon = rectangle(4, 4);
        polygon.translate(Point(scale_(x), scale_(y)));
        polygon.make_clockwise();
        holes.push_back(make_loop(polygon));
        holes.back().set_loop_role(elrPerimeterHole);
    };
    add_hole(10, 8);
    double total_gap = 40. - 12.;
    SECTION("one hole") {}
    SECTION("separate X positions") { add_hole(40, 15); total_gap += 40. - 19.; }
    SECTION("three holes in the same Y direction") {
        add_hole(10, 20);
        add_hole(10, 30);
        total_gap = 6. + 6. + 8.;
        std::reverse(holes.begin(), holes.end()); // independent of input order
    }
    SECTION("reversed exterior") { outer.reverse(); }
    SECTION("reversed hole input") { holes.front().reverse(); }
    SECTION("dense vertices and path boundaries at both attachments") {
        for (ExtrusionLoop *loop : {&outer, &holes.front()}) {
            const ExtrusionPath prototype = loop->paths.front();
            const Points points = prototype.polyline.points;
            const coord_t top = get_extents(loop->polygon()).max.y();
            loop->paths.clear();
            for (size_t i = 1; i < points.size(); ++i) {
                Points edge {points[i - 1]};
                if (points[i - 1].y() == top && points[i].y() == top) {
                    for (double x : {12.1, 12.2, 12.3}) edge.emplace_back(coord_t(scale_(x)), top);
                    if (points[i - 1].x() > points[i].x()) std::reverse(edge.begin() + 1, edge.end());
                }
                edge.push_back(points[i]);
                for (size_t j = 1; j < edge.size(); ++j) {
                    ExtrusionPath path = prototype;
                    path.polyline = Polyline {edge[j - 1], edge[j]};
                    loop->paths.push_back(std::move(path));
                }
            }
        }
    }
    SECTION("segmented hole with different flow") {
        const ExtrusionPath prototype = holes.front().paths.front();
        const Points points = prototype.polyline.points;
        holes.front().paths.clear();
        for (size_t i = 1; i < points.size(); ++i) {
            ExtrusionPath path = prototype;
            path.mm3_per_mm *= 1. + 0.1 * i;
            path.polyline = Polyline {points[i - 1], points[i]};
            holes.front().paths.push_back(std::move(path));
        }
    }
    ExPolygon material(outer.polygon());
    material.contour.make_counter_clockwise();
    double boundary_length = outer.length();
    for (const ExtrusionLoop &hole : holes) {
        material.holes.push_back(hole.polygon());
        material.holes.back().make_clockwise();
        boundary_length += hole.length();
    }
    const double width = outer.paths.front().width;
    const double spacing = Flow::rounded_rectangle_extrusion_spacing(width, outer.paths.front().height);
    // A large grid pitch isolates the hole connectors from ordinary fins.
    REQUIRE(AeroWing::connect_holes(outer, holes, 1000.));
    REQUIRE(outer.loop_role() & elrAeroWing);
    check_closed(outer);
    size_t downward_connectors = 0;
    Points connector_ports;
    for (const ExtrusionPath &path : outer.paths) {
        const Points &points = path.polyline.points;
        if (points.size() == 4 && points.front().x() == points.back().x() &&
            points[1].x() == points[2].x() && points[1].x() == points.front().x()) {
            REQUIRE(points.front().y() > points.back().y());
            REQUIRE(points.front().y() > points[1].y());
            REQUIRE(points[2].y() > points.back().y());
            connector_ports.push_back(points.front());
            connector_ports.push_back(points.back());
            ++downward_connectors;
        }
    }
    REQUIRE(downward_connectors == holes.size());
    // Apart from closing the layer loop, no point may be revisited: the two
    // ports replace the shared junctions, including between chained holes.
    Points traversal;
    for (const ExtrusionPath &path : outer.paths)
        for (const Point &point : path.polyline.points)
            if (traversal.empty() || traversal.back() != point) traversal.push_back(point);
    REQUIRE(traversal.front() == traversal.back());
    traversal.pop_back();
    std::map<std::pair<coord_t, coord_t>, std::vector<size_t>> visits;
    for (size_t i = 0; i < traversal.size(); ++i)
        visits[{traversal[i].x(), traversal[i].y()}].push_back(i);
    for (const auto &visit : visits) {
        REQUIRE(visit.second.size() == 1);
    }
    for (size_t i = 0; i < traversal.size(); ++i) {
        const Line a(traversal[i], traversal[(i + 1) % traversal.size()]);
        for (size_t j = i + 1; j < traversal.size(); ++j) {
            if (j == i + 1 || (j + 1) % traversal.size() == i) continue;
            const Line b(traversal[j], traversal[(j + 1) % traversal.size()]);
            Point intersection;
            REQUIRE_FALSE(a.intersection(b, &intersection));
        }
    }
    for (const ExtrusionPath &path : outer.paths)
        REQUIRE(diff_pl(path.polyline, offset(material, 2.f)).empty());
    const double connectors_length = 2. * total_gap - holes.size() * 2. * spacing;
    REQUIRE(unscale<double>(outer.length() - boundary_length) == Approx(connectors_length).margin(1e-4));
    Polylines generated;
    outer.collect_polylines(generated);
    for (const ExtrusionLoop &hole : holes) {
        size_t cuts = 0;
        for (const Point &port : connector_ports) {
            bool on_hole = false;
            for (const ExtrusionPath &path : hole.paths) {
                const Points &points = path.polyline.points;
                for (size_t i = 1; i < points.size(); ++i)
                    if (Line(points[i - 1], points[i]).distance_to(port) <= 2.) on_hole = true;
            }
            if (on_hole) ++cuts;
        }
        REQUIRE(cuts >= 1);
        // Each hole is followed once except for the short gaps at its ports.
        Polylines hole_paths;
        hole.collect_polylines(hole_paths);
        double covered_length = 0.;
        for (const Polyline &part : intersection_pl(generated, offset(hole_paths, 2.f)))
            covered_length += part.length();
        REQUIRE(covered_length == Approx(hole.length() - cuts * scale_(spacing)).margin(100.));
    }
}

TEST_CASE("AeroWing leaves the exterior intact when a hole cannot be connected", "[AeroWing]")
{
    // A slot beside the route leaves no room for the outward lane at
    // x + lane spacing, and no other boundary lies above the hole.
    ExtrusionLoop outer = make_loop(Polygon {{0., 0.}, {scale_(30.), 0.}, {scale_(30.), scale_(20.)},
                                             {scale_(15.6), scale_(20.)}, {scale_(15.6), scale_(12.5)},
                                             {scale_(15.2), scale_(12.5)}, {scale_(15.2), scale_(20.)}, {0., scale_(20.)}});
    const ExtrusionLoop original = outer;
    Polygon polygon = rectangle(4, 4);
    polygon.translate(Point(scale_(13.), scale_(8.)));
    polygon.make_clockwise();
    ExtrusionLoop hole = make_loop(polygon);
    hole.set_loop_role(elrPerimeterHole);
    REQUIRE_FALSE(AeroWing::connect_holes(outer, {hole}, 1000.));
    REQUIRE(outer.loop_role() == original.loop_role());
    REQUIRE(outer.paths.size() == original.paths.size());
    REQUIRE(outer.paths.front().polyline.points == original.paths.front().polyline.points);
}

TEST_CASE("AeroWing rejects a hole whose wall would overlap the skin above it", "[AeroWing]")
{
    // Perimeter centrelines closer than one extrusion width (0.45 mm here).
    const double gap = GENERATE(0.2, 0.44);
    ExtrusionLoop outer = make_loop(rectangle(30, 20));
    const ExtrusionLoop original = outer;
    Polygon polygon = rectangle(4, 4);
    polygon.translate(Point(scale_(13.), scale_(16. - gap)));
    polygon.make_clockwise();
    ExtrusionLoop hole = make_loop(polygon);
    hole.set_loop_role(elrPerimeterHole);
    REQUIRE_FALSE(AeroWing::connect_holes(outer, {hole}, 20.));
    REQUIRE(outer.loop_role() == original.loop_role());
    REQUIRE(outer.paths.size() == original.paths.size());
    REQUIRE(outer.paths.front().polyline.points == original.paths.front().polyline.points);
}

TEST_CASE("AeroWing connects a hole closer to the skin than two extrusion widths", "[AeroWing]")
{
    // The perimeter centrelines of the hole and the skin above it are only
    // `gap` apart: less than two extrusion widths (0.45 mm here), as for a
    // carbon rod close to a thin wing skin. Such holes used to be rejected.
    // Vertical gaps at the hole centre; the last one is the ordinary case.
    const double gap = GENERATE(0.5, 0.53, 0.85, 1.2);
    const bool round_hole = GENERATE(false, true);
    ExtrusionLoop outer;
    Polygon polygon;
    if (round_hole) {
        // A rod below a skin sloping down toward +X, like an airfoil's upper surface.
        outer = make_loop(Polygon {{0., 0.}, {scale_(30.), 0.}, {scale_(30.), scale_(17.)}, {0., scale_(23.)}});
        const double radius = 2.86;
        const Vec2d centre(15., 20. - gap - radius);
        for (int i = 0; i < 72; ++i) {
            const double angle = 2. * PI * i / 72.;
            polygon.points.emplace_back(scale_(centre.x() + radius * std::cos(angle)), scale_(centre.y() + radius * std::sin(angle)));
        }
    } else {
        outer = make_loop(rectangle(30, 20));
        polygon = rectangle(4, 4);
        polygon.translate(Point(scale_(13.), scale_(16. - gap)));
    }
    polygon.make_clockwise();
    ExtrusionLoop hole = make_loop(polygon);
    hole.set_loop_role(elrPerimeterHole);
    ExPolygon material(outer.polygon());
    material.contour.make_counter_clockwise();
    material.holes.push_back(hole.polygon());
    material.holes.back().make_clockwise();
    const double spacing = Flow::rounded_rectangle_extrusion_spacing(hole.paths.front().width, hole.paths.front().height);

    REQUIRE(AeroWing::connect_holes(outer, {hole}, 1000.));
    REQUIRE(outer.loop_role() & elrAeroWing);
    check_closed(outer);
    for (const ExtrusionPath &path : outer.paths)
        REQUIRE(diff_pl(path.polyline, offset(material, 2.f)).empty());
    // One continuous traversal that never crosses itself.
    Points traversal;
    for (const ExtrusionPath &path : outer.paths)
        for (const Point &point : path.polyline.points)
            if (traversal.empty() || traversal.back() != point) traversal.push_back(point);
    REQUIRE(traversal.front() == traversal.back());
    traversal.pop_back();
    for (size_t i = 0; i < traversal.size(); ++i) {
        const Line a(traversal[i], traversal[(i + 1) % traversal.size()]);
        for (size_t j = i + 1; j < traversal.size(); ++j) {
            if (j == i + 1 || (j + 1) % traversal.size() == i) continue;
            Point intersection;
            REQUIRE_FALSE(a.intersection(Line(traversal[j], traversal[(j + 1) % traversal.size()]), &intersection));
        }
    }
    // The hole is followed once, apart from the opening between its ports.
    Polylines generated, hole_paths;
    outer.collect_polylines(generated);
    hole.collect_polylines(hole_paths);
    double covered_length = 0.;
    for (const Polyline &part : intersection_pl(generated, offset(hole_paths, 2.f)))
        covered_length += part.length();
    REQUIRE(covered_length == Approx(hole.length() - scale_(spacing)).margin(scale_(0.05)));
}

TEST_CASE("AeroWing treats only tiny fragments of a section as negligible", "[AeroWing]")
{
    const double main_area = sqr(scale_(10.)) * 50.; // 50 cm2 wing section
    REQUIRE(AeroWing::is_negligible_island(sqr(scale_(0.5)), main_area, 0.42));
    REQUIRE(AeroWing::is_negligible_island(0., main_area, 0.42));
    // Absolute limit: four line widths square.
    REQUIRE_FALSE(AeroWing::is_negligible_island(sqr(scale_(1.8)), main_area, 0.42));
    // Relative limit: 5% of the main section.
    REQUIRE_FALSE(AeroWing::is_negligible_island(sqr(scale_(1.)), sqr(scale_(4.)), 0.42));
    REQUIRE_FALSE(AeroWing::is_negligible_island(std::numeric_limits<double>::quiet_NaN(), main_area, 0.42));
}

TEST_CASE("AeroWing shortens grid fins at the first hole instead of dropping them", "[AeroWing]")
{
    ExtrusionLoop outer = make_loop(rectangle(60, 40));
    Polygon hole_polygon = rectangle(20, 10);
    hole_polygon.translate(Point(scale_(15.), scale_(10.)));
    const double width = outer.paths.front().width;
    const double lane_spacing = Flow::rounded_rectangle_extrusion_spacing(width, outer.paths.front().height);
    double expected_tip_y = 10. - width;
    bool second_hole = false;
    std::vector<AeroWing::StiffenerGrid> grids {{10., 0.}};
    SECTION("rectangular hole") {}
    SECTION("two stiffener grids with a hole") { grids.push_back({12., 45.}); }
    SECTION("sloping lower hole boundary") {
        hole_polygon = Polygon {{scale_(15.), scale_(10.)}, {scale_(35.), scale_(14.)},
                                {scale_(35.), scale_(24.)}, {scale_(15.), scale_(20.)}};
        expected_tip_y = 10. + (20. - lane_spacing - 15.) * 0.2 - width;
    }
    SECTION("hole intersects only the offset pass") {
        hole_polygon = rectangle(4.8, 10);
        hole_polygon.translate(Point(scale_(15.), scale_(10.)));
    }
    SECTION("nearest of two holes along Y") { second_hole = true; }
    hole_polygon.make_clockwise();
    std::vector<ExtrusionLoop> holes {make_loop(hole_polygon)};
    holes.back().set_loop_role(elrPerimeterHole);
    if (second_hole) {
        Polygon polygon = rectangle(20, 6);
        polygon.translate(Point(scale_(15.), scale_(26.)));
        polygon.make_clockwise();
        holes.push_back(make_loop(polygon));
        holes.back().set_loop_role(elrPerimeterHole);
    }
    ExPolygon material(outer.polygon());
    for (const ExtrusionLoop &hole : holes) material.holes.push_back(hole.polygon());
    REQUIRE(AeroWing::connect_holes(outer, holes, grids));
    check_closed(outer);
    bool found_shortened = false, found_unaffected = false;
    for (const ExtrusionPath &path : outer.paths) {
        REQUIRE(diff_pl(path.polyline, offset(material, 2.f)).empty());
        // Rectangular/polygonal boundaries and connectors have fewer vertices.
        if (path.polyline.points.size() < 17) continue;
        coord_t tip_y = path.first_point().y();
        for (const Point &point : path.polyline.points) tip_y = std::max(tip_y, point.y());
        if (path.last_point().x() == scaled_mm(20.)) {
            found_shortened = true;
            REQUIRE(unscale<double>(tip_y) == Approx(expected_tip_y).margin(2e-6));
        }
        if (path.last_point().x() == scaled_mm(10.)) {
            found_unaffected = true;
            REQUIRE(unscale<double>(tip_y) == Approx(40. - width).margin(2e-6));
        }
    }
    REQUIRE(found_shortened);
    REQUIRE(found_unaffected);
}

TEST_CASE("AeroWing preserves holes during slicing and rejects separate islands", "[AeroWing]")
{
    Model model;
    ModelObject *object = model.add_object();
    TriangleMesh solid = make_cube(30, 20, 3);
    bool islands = false;
    SECTION("negative volume") {
        object->add_volume(solid);
        TriangleMesh hole = make_cube(4, 4, 5);
        hole.translate(13, 8, -1);
        object->add_volume(hole)->set_type(ModelVolumeType::NEGATIVE_VOLUME);
    }
    SECTION("enclosed cavity in the mesh") {
        TriangleMesh hole = make_cube(4, 4, 1);
        hole.translate(13, 8, 1);
        hole.flip_triangles();
        solid.merge(hole);
    }
    SECTION("two islands in the mesh") {
        islands = true;
        TriangleMesh island = make_cube(10, 10, 3);
        island.translate(40, 0, 0);
        solid.merge(island);
    }
    if (object->volumes.empty())
        object->add_volume(solid);
    object->add_instance();
    object->ensure_on_bed();
    DynamicPrintConfig config = test_config();
    config.set_key_value("aero_wing_mode", new ConfigOptionBool(true));
    config.set_key_value("spiral_mode", new ConfigOptionBool(true));
    config.set_key_value("wall_loops", new ConfigOptionInt(1));
    config.set_key_value("bottom_shell_layers", new ConfigOptionInt(1));
    config.set_key_value("bottom_shell_thickness", new ConfigOptionFloat(0.));
    config.set_key_value("detect_overhang_wall", new ConfigOptionBool(false));
    Print print;
    print.set_status_silent();
    print.auto_assign_extruders(object);
    print.apply(model, config);
    if (islands) {
        REQUIRE_THROWS_AS(print.process(), SlicingError);
    } else {
        print.process();
        size_t layers_with_holes = 0;
        for (const Layer *layer : print.objects().front()->layers()) {
            if (layer->id() < 1) continue;
            const LayerRegion *region = layer->regions().front();
            if (region->slices.surfaces.front().expolygon.holes.empty()) continue;
            ++layers_with_holes;
            REQUIRE(region->perimeters.entities.size() == 1);
            const auto *wrapper = dynamic_cast<const ExtrusionEntityCollection *>(region->perimeters.entities.front());
            REQUIRE(wrapper != nullptr);
            // GCode::Region::append must forward the loop, not its collection.
            REQUIRE(wrapper->can_sort());
            REQUIRE(wrapper->entities.size() == 1);
            REQUIRE(dynamic_cast<const ExtrusionLoop *>(wrapper->entities.front()) != nullptr);
            const auto perimeters = region->perimeters.flatten();
            REQUIRE(perimeters.items_count() == 1);
            const auto *loop = dynamic_cast<const ExtrusionLoop *>(perimeters.entities.front());
            REQUIRE(loop != nullptr);
            REQUIRE(loop->loop_role() & elrAeroWing);
            check_closed(*loop);
        }
        REQUIRE(layers_with_holes > 0);
    }
}

TEST_CASE("AeroWing slices a hole close to the skin and omits tiny fragments", "[AeroWing]")
{
    Model model;
    ModelObject *object = model.add_object();
    TriangleMesh solid = make_cube(30, 20, 3);
    bool fragment = false;
    SECTION("hole 1 mm below the +Y skin") {
        // Thinner than two wall widths plus a connector, as in a thin wing.
        object->add_volume(solid);
        TriangleMesh hole = make_cube(4, 4, 5);
        hole.translate(13, 15, -1);
        object->add_volume(hole)->set_type(ModelVolumeType::NEGATIVE_VOLUME);
    }
    SECTION("tiny separate fragment") {
        // Like the nose pinched off ahead of an elevon cutout near a wing tip.
        fragment = true;
        TriangleMesh sliver = make_cube(0.6, 0.6, 3);
        sliver.translate(35, 0, 0);
        solid.merge(sliver);
        object->add_volume(solid);
    }
    SECTION("fragment split off by a neck narrower than one line width") {
        // A single slice whose outer wall splits in two, like the nose ahead of
        // an elevon cutout just before it separates. The shells overlap.
        fragment = true;
        TriangleMesh neck = make_cube(0.4, 0.15, 3);
        neck.translate(29.9, 0.6, 0);
        TriangleMesh nose = make_cube(2., 2., 3);
        nose.translate(30.2, 0.1, 0);
        solid.merge(neck);
        solid.merge(nose);
        object->add_volume(solid);
    }
    object->add_instance();
    object->ensure_on_bed();
    DynamicPrintConfig config = test_config();
    config.set_key_value("aero_wing_mode", new ConfigOptionBool(true));
    config.set_key_value("spiral_mode", new ConfigOptionBool(true));
    config.set_key_value("wall_loops", new ConfigOptionInt(1));
    config.set_key_value("bottom_shell_layers", new ConfigOptionInt(1));
    config.set_key_value("bottom_shell_thickness", new ConfigOptionFloat(0.));
    config.set_key_value("detect_overhang_wall", new ConfigOptionBool(false));
    Print print;
    print.set_status_silent();
    print.auto_assign_extruders(object);
    print.apply(model, config);
    print.process();
    size_t spiral_layers = 0;
    for (const Layer *layer : print.objects().front()->layers()) {
        if (layer->id() < 1) continue;
        ++spiral_layers;
        const auto perimeters = layer->regions().front()->perimeters.flatten();
        REQUIRE(perimeters.items_count() == 1);
        const auto *loop = dynamic_cast<const ExtrusionLoop *>(perimeters.entities.front());
        REQUIRE(loop != nullptr);
        REQUIRE(loop->loop_role() & elrAeroWing);
        check_closed(*loop);
        if (!fragment) {
            // The single loop follows the hole: it runs along the hole's lower
            // wall, half a line width below the hole, across the hole centre.
            // Object coordinates are centred on the cube.
            const double wall_y = 5. - 0.5 * loop->paths.front().width;
            bool visits_hole = false;
            for (const ExtrusionPath &path : loop->paths)
                for (const Line &line : path.polyline.lines())
                    visits_hole |= std::abs(unscale<double>(line.a.y()) - wall_y) < 0.01 &&
                                   std::abs(unscale<double>(line.b.y()) - wall_y) < 0.01 &&
                                   std::min(line.a.x(), line.b.x()) < 0 && std::max(line.a.x(), line.b.x()) > 0;
            REQUIRE(visits_hole);
        } else {
            // The wall kept is the 30 mm wide main section's, without the fragment.
            Polylines printed;
            loop->collect_polylines(printed);
            const double extent = unscale<double>(get_extents(printed).size().x());
            REQUIRE(extent > 29.);
            REQUIRE(extent < 30.);
        }
    }
    REQUIRE(spiral_layers > 0);
    const auto state = print.objects().front()->step_state_with_warnings(posPerimeters);
    const bool warned = std::any_of(state.warnings.begin(), state.warnings.end(), [](const PrintStateBase::Warning &warning) {
        return warning.message.find("AeroWing omitted tiny fragments") != std::string::npos;
    });
    REQUIRE(warned == fragment);
}

TEST_CASE("AeroWing paths remain a continuous rising extrusion through SpiralVase", "[AeroWing]")
{
    ExtrusionLoop loop = make_loop(rectangle(30, 20));
    REQUIRE(AeroWing::add_stiffener(loop));
    PrintConfig config;
    config.aero_wing_mode.value = true;
    config.spiral_mode.value = true;
    config.spiral_mode_smooth.value = true; // AeroWing must bypass nearest-segment smoothing.
    config.use_relative_e_distances.value = true;
    SpiralVase spiral(config);
    const Point start = loop.first_point();
    std::ostringstream initial;
    initial << "G1 Z0.2\nG1 X" << unscale<double>(start.x()) << " Y" << unscale<double>(start.y()) << "\n";
    spiral.process_layer(initial.str(), false);
    spiral.enable(true);
    GCodeReader reader;
    reader.apply_config(config);
    reader.parse_buffer(initial.str());
    for (int layer = 2; layer <= 4; ++layer) {
        std::ostringstream gcode;
        gcode << std::fixed << std::setprecision(6) << "G1 Z" << 0.2 * layer << '\n';
        Points targets;
        for (const ExtrusionPath &path : loop.paths)
            for (size_t i = 1; i < path.polyline.points.size(); ++i) {
                const Point &p = path.polyline.points[i];
                targets.push_back(p);
                gcode << "G1 X" << unscale<double>(p.x()) << " Y" << unscale<double>(p.y()) << " E0.1\n";
            }
        size_t moves = 0;
        const std::string output = spiral.process_layer(gcode.str(), false);
        reader.parse_buffer(output, [&](GCodeReader &r, const GCodeReader::GCodeLine &line) {
            if (!line.cmd_is("G1") || line.dist_XY(r) == 0.) return;
            REQUIRE(line.extruding(r));
            REQUIRE(line.has_z());
            REQUIRE(line.new_Z(r) >= r.z());
            REQUIRE(moves < targets.size());
            REQUIRE(line.new_X(r) == Approx(unscale<double>(targets[moves].x())).margin(0.00001));
            REQUIRE(line.new_Y(r) == Approx(unscale<double>(targets[moves].y())).margin(0.00001));
            ++moves;
        });
        REQUIRE(moves == targets.size());
        REQUIRE(reader.z() == Approx(0.2 * layer));
    }
}

TEST_CASE("AeroWing integrates with sliced cube perimeters and invalidation", "[AeroWing]")
{
    Model model;
    ModelObject *object = model.add_object();
    object->add_volume(make_cube(30, 20, 3));
    size_t hole_count = 0;
    SECTION("solid section") {}
    SECTION("one through hole") { hole_count = 1; }
    SECTION("two through holes aligned along Y") { hole_count = 2; }
    for (size_t i = 0; i < hole_count; ++i) {
        TriangleMesh hole = make_cube(4, 4, 5);
        hole.translate(8, 4 + 8 * i, -1);
        object->add_volume(hole)->set_type(ModelVolumeType::NEGATIVE_VOLUME);
    }
    object->add_instance();
    object->ensure_on_bed();
    DynamicPrintConfig config = test_config();
    config.set_key_value("spiral_mode", new ConfigOptionBool(true));
    config.set_key_value("aero_wing_mode", new ConfigOptionBool(true));
    config.set_key_value("aero_wing_stiffener_spacing", new ConfigOptionFloat(10.));
    // Grid fins only; the ties of rod holes are checked at the end.
    config.set_key_value("aero_wing_rod_hole_stiffeners", new ConfigOptionBool(false));
    config.set_key_value("wall_loops", new ConfigOptionInt(1));
    config.set_key_value("bottom_shell_layers", new ConfigOptionInt(2));
    config.set_key_value("bottom_shell_thickness", new ConfigOptionFloat(0.));
    config.set_key_value("top_shell_layers", new ConfigOptionInt(0));
    config.set_key_value("sparse_infill_density", new ConfigOptionPercent(0.));
    config.set_key_value("detect_overhang_wall", new ConfigOptionBool(false));
    config.set_key_value("use_relative_e_distances", new ConfigOptionBool(true));
    config.set_key_value("enable_prime_tower", new ConfigOptionBool(false));
    config.set_key_value("brim_type", new ConfigOptionEnum<BrimType>(btNoBrim));
    config.set_key_value("skirt_loops", new ConfigOptionInt(0));
    config.set_key_value("skirt_height", new ConfigOptionInt(0));
    Print print;
    print.set_status_silent();
    print.set_no_check_flag(true);
    print.auto_assign_extruders(object);
    print.apply(model, config);
    REQUIRE(print.objects().size() == 1);
    print.process();
    size_t fins = 0;
    for (const Layer *layer : print.objects().front()->layers()) {
        const auto perimeters = layer->regions().front()->perimeters.flatten();
        if (layer->id() < 2) {
            REQUIRE(perimeters.items_count() == hole_count + 1);
            for (const ExtrusionEntity *entity : perimeters.entities) {
                const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity);
                REQUIRE(loop != nullptr);
                REQUIRE_FALSE(loop->loop_role() & elrAeroWing);
                check_closed(*loop);
            }
            continue;
        }
        REQUIRE(perimeters.items_count() == 1);
        const auto *loop = dynamic_cast<const ExtrusionLoop *>(perimeters.entities.front());
        REQUIRE(loop != nullptr);
        check_closed(*loop);
        if (layer->id() >= 2) {
            REQUIRE(loop->loop_role() & elrAeroWing);
            REQUIRE(std::count_if(loop->paths.begin(), loop->paths.end(), [](const ExtrusionPath &path) {
                return path.polyline.points.size() >= 17;
            }) == 3);
            ++fins;
        }
        else REQUIRE_FALSE(loop->loop_role() & elrAeroWing);
    }
    REQUIRE(fins > 2);

    // Exercise the real exporter, including loop orientation, seam placement,
    // simplification, and the serial SpiralVase pipeline.
    const auto filename = boost::filesystem::temp_directory_path() / boost::filesystem::unique_path("aerowing-%%%%-%%%%.gcode");
    GCodeProcessorResult result;
    print.export_gcode(filename.string(), &result, nullptr);
    std::ifstream file(filename.string());
    REQUIRE(file.good());
    const std::string exported((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
    file.close();
    boost::filesystem::remove(filename);
    GCodeReader reader;
    reader.apply_config(config);
    const std::string layer_tag = ";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Layer_Change);
    int layer_id = -1;
    size_t spiral_moves = 0;
    reader.parse_buffer(exported, [&](GCodeReader &r, const GCodeReader::GCodeLine &line) {
        if (line.raw() == layer_tag) ++layer_id;
        // Skip the bottom, transition, and last layer (which contains ramp-out).
        if (layer_id <= 2 || layer_id + 1 >= int(print.objects().front()->layers().size())) return;
        if (line.cmd_is("G0") || line.cmd_is("G1")) {
            REQUIRE_FALSE(line.retracting(r));
            if (line.dist_XY(r) > 0.) {
                REQUIRE(line.extruding(r));
                REQUIRE(line.has_z());
                REQUIRE(line.new_Z(r) >= r.z());
                ++spiral_moves;
            }
        }
    });
    REQUIRE(spiral_moves > 20);

    // An angle change must regenerate the walls, anchored after the solid bottom.
    const double tilt = 10.;
    config.set_key_value("aero_wing_stiffener_angle", new ConfigOptionFloat(tilt));
    print.apply(model, config);
    REQUIRE_FALSE(print.objects().front()->is_step_done(posPerimeters));
    print.process();
    double first_spiral_z = 0.;
    coord_t first_root_x = 0;
    for (const Layer *layer : print.objects().front()->layers()) {
        if (layer->id() < 2) continue;
        const auto perimeters = layer->regions().front()->perimeters.flatten();
        const auto *loop = dynamic_cast<const ExtrusionLoop *>(perimeters.entities.front());
        REQUIRE(loop != nullptr);
        REQUIRE(loop->loop_role() & elrAeroWing);
        check_closed(*loop);
        const Point &root = last_fin(*loop).last_point();
        if (layer->id() == 2) {
            first_spiral_z = layer->slice_z;
            first_root_x = root.x();
        }
        REQUIRE(unscale<double>(root.x() - first_root_x) ==
                Approx((layer->slice_z - first_spiral_z) * std::tan(tilt * PI / 180.)).margin(1.5 * SCALING_FACTOR));
    }

    config.set_key_value("aero_wing_stiffener_spacing", new ConfigOptionFloat(20.));
    print.apply(model, config);
    REQUIRE_FALSE(print.objects().front()->is_step_done(posPerimeters));
    print.process();
    for (const Layer *layer : print.objects().front()->layers()) {
        if (layer->id() < 2) continue;
        const auto perimeters = layer->regions().front()->perimeters.flatten();
        const auto *loop = dynamic_cast<const ExtrusionLoop *>(perimeters.entities.front());
        REQUIRE(loop != nullptr);
        REQUIRE(std::count_if(loop->paths.begin(), loop->paths.end(), [](const ExtrusionPath &path) {
            return path.polyline.points.size() >= 17;
        }) == 1);
    }

    // Every second-set setting must invalidate and regenerate the perimeters.
    for (const std::string &key : {"aero_wing_secondary_stiffeners",
                                   "aero_wing_secondary_stiffener_spacing",
                                   "aero_wing_secondary_stiffener_angle"}) {
        if (key == "aero_wing_secondary_stiffeners")
            config.set_key_value(key, new ConfigOptionBool(true));
        else
            config.set_key_value(key, new ConfigOptionFloat(key == "aero_wing_secondary_stiffener_spacing" ? 6. : 30.));
        print.apply(model, config);
        REQUIRE_FALSE(print.objects().front()->is_step_done(posPerimeters));
        print.process();
    }
    bool added_fins = false;
    for (const Layer *layer : print.objects().front()->layers()) {
        if (layer->id() < 2) continue;
        const auto perimeters = layer->regions().front()->perimeters.flatten();
        REQUIRE(perimeters.items_count() == 1);
        const auto *loop = dynamic_cast<const ExtrusionLoop *>(perimeters.entities.front());
        REQUIRE(loop != nullptr);
        check_closed(*loop);
        added_fins |= std::count_if(loop->paths.begin(), loop->paths.end(), [](const ExtrusionPath &path) {
            return path.polyline.points.size() >= 17;
        }) > 1;
    }
    REQUIRE(added_fins);
    config.set_key_value("aero_wing_secondary_stiffeners", new ConfigOptionBool(false));
    print.apply(model, config);
    REQUIRE_FALSE(print.objects().front()->is_step_done(posPerimeters));
    print.process();
    for (const Layer *layer : print.objects().front()->layers()) {
        if (layer->id() < 2) continue;
        const auto perimeters = layer->regions().front()->perimeters.flatten();
        const auto *loop = dynamic_cast<const ExtrusionLoop *>(perimeters.entities.front());
        REQUIRE(loop != nullptr);
        REQUIRE(std::count_if(loop->paths.begin(), loop->paths.end(), [](const ExtrusionPath &path) {
            return path.polyline.points.size() >= 17;
        }) == 1);
    }

    // Used as stiffeners, the holes are also tied to the skin below: a single tie
    // reaches the lowest of the holes aligned along Y.
    config.set_key_value("aero_wing_rod_hole_stiffeners", new ConfigOptionBool(true));
    print.apply(model, config);
    REQUIRE_FALSE(print.objects().front()->is_step_done(posPerimeters));
    print.process();
    for (const Layer *layer : print.objects().front()->layers()) {
        if (layer->id() < 2) continue;
        const auto perimeters = layer->regions().front()->perimeters.flatten();
        const auto *loop = dynamic_cast<const ExtrusionLoop *>(perimeters.entities.front());
        REQUIRE(loop != nullptr);
        check_closed(*loop);
        REQUIRE(std::count_if(loop->paths.begin(), loop->paths.end(), [](const ExtrusionPath &path) {
            return path.polyline.points.size() >= 17;
        }) == (hole_count > 0 ? 2 : 1));
    }

    config.set_key_value("aero_wing_mode", new ConfigOptionBool(false));
    print.apply(model, config);
    REQUIRE_FALSE(print.objects().front()->is_step_done(posSlice));
    print.process();
    for (const Layer *layer : print.objects().front()->layers()) {
        const auto perimeters = layer->regions().front()->perimeters.flatten();
        const auto *loop = dynamic_cast<const ExtrusionLoop *>(perimeters.entities.front());
        REQUIRE(loop != nullptr);
        REQUIRE_FALSE(loop->loop_role() & elrAeroWing);
    }
}

TEST_CASE("AeroWing bonds stiffener tips to the wall they point at", "[AeroWing]")
{
    const bool clockwise = GENERATE(false, true);
    Polygon polygon = rectangle(100, 20);
    bool flat = false;
    SECTION("flat skin") { flat = true; }
    SECTION("skin falling toward +X") {
        polygon = Polygon {{0., 0.}, {scale_(100.), 0.}, {scale_(100.), scale_(12.)}, {0., scale_(24.)}};
    }
    SECTION("skin rising toward +X") {
        polygon = Polygon {{0., 0.}, {scale_(100.), 0.}, {scale_(100.), scale_(24.)}, {0., scale_(12.)}};
    }
    SECTION("curved skin") { polygon = naca_section(0., 100., 0.2); }
    if (clockwise) polygon.reverse();
    ExtrusionLoop loop = make_loop(polygon);
    const double width = loop.paths.front().width;
    const double spacing = Flow::rounded_rectangle_extrusion_spacing(width, loop.paths.front().height);
    AeroWing::StiffenerLayout layout;
    layout.grids.push_back({20., 0.});
    ExtrusionLoop touching = loop;
    REQUIRE(AeroWing::add_stiffeners(touching, layout, 0., scale_(50.)));
    layout.bond_tips = true;
    REQUIRE(AeroWing::add_stiffeners(loop, layout, 0., scale_(50.)));
    check_closed(loop);
    polygon.make_counter_clockwise();
    const auto fins = fins_of(loop);
    REQUIRE(fins.size() == fins_of(touching).size());
    REQUIRE(!fins.empty());
    for (const ExtrusionPath *fin : fins) {
        REQUIRE(diff_pl(fin->polyline, offset(polygon, 2.f)).empty());
        // The tip overlaps the far wall like adjacent perimeters: one spacing
        // between centre lines, wherever that wall is closest to it.
        REQUIRE(tip_clearance(*fin, polygon) == Approx(spacing).margin(0.002));
    }
    // Without bonding, the tip stops one full line width below a flat wall.
    if (flat)
        for (const ExtrusionPath *fin : fins_of(touching))
            REQUIRE(tip_clearance(*fin, polygon) == Approx(width).margin(1e-5));
}

TEST_CASE("AeroWing bonds a stiffener to the first hole above it", "[AeroWing]")
{
    ExtrusionLoop outer = make_loop(rectangle(60, 40));
    Polygon hole_polygon;
    for (int i = 0; i < 72; ++i) {
        const double angle = 2. * PI * i / 72.;
        hole_polygon.points.emplace_back(scale_(20. + 3. * std::cos(angle)), scale_(20. + 3. * std::sin(angle)));
    }
    hole_polygon.make_clockwise();
    std::vector<ExtrusionLoop> holes {make_loop(hole_polygon)};
    holes.back().set_loop_role(elrPerimeterHole);
    const double spacing = Flow::rounded_rectangle_extrusion_spacing(outer.paths.front().width, outer.paths.front().height);
    AeroWing::StiffenerLayout layout;
    layout.sites.push_back({scaled_mm(19.), 1});
    layout.bond_tips = true;
    REQUIRE(AeroWing::connect_holes(outer, holes, layout));
    check_closed(outer);
    const auto fins = fins_of(outer);
    REQUIRE(fins.size() == 1);
    REQUIRE(fins.front()->last_point().x() == scaled_mm(19.));
    REQUIRE(tip_clearance(*fins.front(), hole_polygon) == Approx(spacing).margin(0.002));
}

TEST_CASE("AeroWing keeps the stiffener with the higher priority", "[AeroWing]")
{
    const bool clockwise = GENERATE(false, true);
    Polygon polygon = rectangle(100, 20);
    if (clockwise) polygon.reverse();
    ExtrusionLoop loop = make_loop(polygon);
    AeroWing::StiffenerLayout layout;
    // Too close to each other: only one can be built.
    layout.sites = {{scaled_mm(50.), 0}, {scaled_mm(50.5), 2}, {scaled_mm(49.8), 1}};
    SECTION("sites") {}
    SECTION("sites and a grid through the same area") { layout.grids.push_back({25., 0.}); }
    REQUIRE(AeroWing::add_stiffeners(loop, layout));
    check_closed(loop);
    std::vector<coord_t> roots;
    for (const ExtrusionPath *fin : fins_of(loop)) roots.push_back(fin->last_point().x());
    std::sort(roots.begin(), roots.end());
    std::vector<coord_t> expected {scaled_mm(50.5)};
    if (!layout.grids.empty()) expected = {scaled_mm(25.), scaled_mm(50.5), scaled_mm(75.)};
    REQUIRE(roots == expected);
}

TEST_CASE("AeroWing lets a lower priority stiffener replace one that does not fit", "[AeroWing]")
{
    // A thin slot from the far wall down to 0.5 mm above the root leaves no
    // room at 50 mm, but the neighbour at 50.6 mm fits.
    const Polygon polygon {{0., 0.}, {scale_(100.), 0.}, {scale_(100.), scale_(20.)}, {scale_(50.25), scale_(20.)},
                           {scale_(50.25), scale_(0.5)}, {scale_(49.75), scale_(0.5)}, {scale_(49.75), scale_(20.)},
                           {0., scale_(20.)}};
    ExtrusionLoop loop = make_loop(polygon);
    AeroWing::StiffenerLayout layout;
    layout.sites = {{scaled_mm(50.), 2}, {scaled_mm(50.7), 1}};
    REQUIRE(AeroWing::add_stiffeners(loop, layout));
    check_closed(loop);
    const auto fins = fins_of(loop);
    REQUIRE(fins.size() == 1);
    REQUIRE(fins.front()->last_point().x() == scaled_mm(50.7));
}

TEST_CASE("AeroWing ties every hole to the wall below it", "[AeroWing]")
{
    ExtrusionLoop outer = make_loop(rectangle(60, 40));
    std::vector<ExtrusionLoop> holes;
    for (const double x : {15., 40.}) {
        Polygon polygon = rectangle(4, 4);
        polygon.translate(Point(scale_(x), scale_(20.)));
        polygon.make_clockwise();
        holes.push_back(make_loop(polygon));
        holes.back().set_loop_role(elrPerimeterHole);
    }
    ExPolygon material(outer.polygon());
    for (const ExtrusionLoop &hole : holes) material.holes.push_back(hole.polygon());
    const double spacing = Flow::rounded_rectangle_extrusion_spacing(outer.paths.front().width, outer.paths.front().height);
    AeroWing::StiffenerLayout layout;
    layout.tie_holes = true;
    layout.bond_tips = true;
    // A lower priority site right beside a tie gives way to it.
    layout.sites.push_back({scaled_mm(17.3), 2});
    REQUIRE(AeroWing::connect_holes(outer, holes, layout));
    check_closed(outer);
    std::vector<coord_t> roots;
    for (const ExtrusionPath *fin : fins_of(outer)) {
        REQUIRE(diff_pl(fin->polyline, offset(material, 2.f)).empty());
        roots.push_back(fin->last_point().x());
        coord_t tip = fin->first_point().y();
        for (const Point &point : fin->polyline.points) tip = std::max(tip, point.y());
        // The tie ends one spacing below the hole, fused with its wall.
        REQUIRE(unscale<double>(tip) == Approx(20. - spacing).margin(1e-5));
    }
    std::sort(roots.begin(), roots.end());
    REQUIRE(roots == std::vector<coord_t>{scaled_mm(17.), scaled_mm(42.)});
}

TEST_CASE("AeroWing plans stiffeners along the thickest station of a tapered swept wing", "[AeroWing]")
{
    // 120 mm root chord tapering to 60 mm over 100 mm, the leading edge swept
    // back by 0.5 mm per mm: the thickest station moves by 0.32 mm per mm.
    std::vector<ExPolygon> sections;
    std::vector<double> z;
    auto chord_at = [](double height) { return 120. - 0.6 * height; };
    for (int layer = 0; layer < 500; ++layer) {
        z.push_back(0.2 * (layer + 1));
        sections.emplace_back(naca_section(0.5 * z.back(), chord_at(z.back()), 0.12));
    }
    // A layer that gets no automatic stiffeners, as below the first spiral layer.
    sections.front() = ExPolygon();
    AeroWing::AutoStiffenerParams params; // 20 mm spacing, 45 degrees, 0.42 mm lines
    const auto sites = AeroWing::plan_stiffeners(sections, z, params);
    REQUIRE(sites.size() == sections.size());
    REQUIRE(sites.front().empty());
    std::vector<double> previous;
    for (size_t i = 1; i < sites.size(); ++i) {
        const double chord = chord_at(z[i]), leading_edge = 0.5 * z[i];
        size_t main = 0;
        std::vector<double> xs;
        for (const AeroWing::StiffenerSite &site : sites[i]) {
            const double x = unscale<double>(site.x);
            xs.push_back(x);
            if (site.priority != AeroWing::main_stiffener_priority) continue;
            ++main;
            // NACA sections are thickest at 30% of the chord.
            REQUIRE(x == Approx(leading_edge + 0.3 * chord).margin(0.02 * chord));
        }
        REQUIRE(main == 1);
        std::sort(xs.begin(), xs.end());
        REQUIRE(xs.front() > leading_edge);
        REQUIRE(xs.back() < leading_edge + chord);
        // At least the spacing apart, which is only stretched where the section is thinner.
        for (size_t k = 1; k < xs.size(); ++k)
            REQUIRE(xs[k] - xs[k - 1] >= params.spacing_mm - 1e-5);
        // Every stiffener continuing from the layer below shifts by at most one
        // layer height (45 degrees).
        for (double x : xs)
            for (double below : previous)
                if (std::abs(x - below) < 2.)
                    REQUIRE(std::abs(x - below) <= 0.2 + 1e-5);
        previous = xs;
    }
    // Fewer stiffeners are needed as the section shrinks toward the tip.
    REQUIRE(sites[1].size() == 4);
    REQUIRE(sites.back().size() == 2);
}

TEST_CASE("AeroWing limits the tilt of planned stiffeners to the printable angle", "[AeroWing]")
{
    // The leading edge sweeps back by 1.5 mm per mm, faster than a 45 degree stiffener can follow.
    const double tilt = GENERATE(30., 45.);
    std::vector<ExPolygon> sections;
    std::vector<double> z;
    for (int layer = 0; layer < 300; ++layer) {
        z.push_back(0.2 * (layer + 1));
        sections.emplace_back(naca_section(1.5 * z.back(), 150., 0.12));
    }
    AeroWing::AutoStiffenerParams params;
    params.max_tilt_degrees = tilt;
    const auto sites = AeroWing::plan_stiffeners(sections, z, params);
    const double reach = 0.2 * std::tan(tilt * PI / 180.) + 1e-5;
    size_t continued = 0;
    for (size_t i = 1; i < sites.size(); ++i)
        for (const AeroWing::StiffenerSite &site : sites[i])
            for (const AeroWing::StiffenerSite &below : sites[i - 1])
                if (below.priority == site.priority && std::abs(unscale<double>(site.x - below.x)) < 2.) {
                    REQUIRE(std::abs(unscale<double>(site.x - below.x)) <= reach);
                    ++continued;
                }
    REQUIRE(continued > 300);
}

TEST_CASE("AeroWing plans a control surface behind a living hinge on its own", "[AeroWing]")
{
    // V notches from both skins leave a 0.5 mm hinge at 70% of a 120 mm chord.
    const double hinge = 84.;
    const Polygons notches {
        Polygon {{scale_(hinge), scale_(0.25)}, {scale_(hinge + 1.5), scale_(20.)}, {scale_(hinge - 1.5), scale_(20.)}},
        Polygon {{scale_(hinge), scale_(-0.25)}, {scale_(hinge - 1.5), scale_(-20.)}, {scale_(hinge + 1.5), scale_(-20.)}}};
    ExPolygons hinged = diff_ex(Polygons{naca_section(0., 120., 0.12)}, notches);
    REQUIRE(hinged.size() == 1);
    std::vector<ExPolygon> sections(100, hinged.front());
    std::vector<double> z;
    for (int layer = 0; layer < 100; ++layer) z.push_back(0.2 * (layer + 1));
    const auto sites = AeroWing::plan_stiffeners(sections, z, AeroWing::AutoStiffenerParams());
    for (const auto &layer : sites) {
        size_t front_main = 0, flap = 0;
        for (const AeroWing::StiffenerSite &site : layer) {
            const double x = unscale<double>(site.x);
            // Nothing stiffens the hinge itself.
            REQUIRE(std::abs(x - hinge) > 2.);
            if (x > hinge) ++flap;
            else if (site.priority == AeroWing::main_stiffener_priority) {
                ++front_main;
                REQUIRE(x == Approx(0.3 * 120.).margin(0.02 * 120.));
            }
        }
        REQUIRE(front_main == 1);
        REQUIRE(flap == 1);
    }
}

TEST_CASE("AeroWing places automatic stiffeners along a sliced tapered wing", "[AeroWing]")
{
    Model model;
    ModelObject *object = model.add_object();
    object->add_volume(make_wing(60., 40., 20., 0.5, 0.15));
    object->add_instance();
    object->ensure_on_bed();
    DynamicPrintConfig config = test_config();
    config.set_key_value("spiral_mode", new ConfigOptionBool(true));
    config.set_key_value("aero_wing_mode", new ConfigOptionBool(true));
    config.set_key_value("aero_wing_stiffener_layout", new ConfigOptionEnum<AeroWingStiffenerLayout>(awslSpanwise));
    config.set_key_value("aero_wing_stiffener_spacing", new ConfigOptionFloat(15.));
    // Only a manual grid has a second set: it adds nothing to an automatic layout.
    config.set_key_value("aero_wing_secondary_stiffeners", new ConfigOptionBool(true));
    config.set_key_value("wall_loops", new ConfigOptionInt(1));
    config.set_key_value("bottom_shell_layers", new ConfigOptionInt(2));
    config.set_key_value("bottom_shell_thickness", new ConfigOptionFloat(0.));
    config.set_key_value("top_shell_layers", new ConfigOptionInt(0));
    config.set_key_value("sparse_infill_density", new ConfigOptionPercent(0.));
    config.set_key_value("detect_overhang_wall", new ConfigOptionBool(false));
    config.set_key_value("detect_thin_wall", new ConfigOptionBool(false));
    config.set_key_value("enable_prime_tower", new ConfigOptionBool(false));
    config.set_key_value("brim_type", new ConfigOptionEnum<BrimType>(btNoBrim));
    config.set_key_value("skirt_loops", new ConfigOptionInt(0));
    Print print;
    print.set_status_silent();
    print.set_no_check_flag(true);
    print.auto_assign_extruders(object);
    print.apply(model, config);
    print.process();
    const PrintObject &print_object = *print.objects().front();
    coord_t previous_main = 0;
    size_t spiral_layers = 0;
    for (const Layer *layer : print_object.layers()) {
        if (layer->id() < 2) {
            REQUIRE(layer->aero_wing_sites.empty());
            continue;
        }
        ++spiral_layers;
        const auto perimeters = layer->regions().front()->perimeters.flatten();
        REQUIRE(perimeters.items_count() == 1);
        const auto *loop = dynamic_cast<const ExtrusionLoop *>(perimeters.entities.front());
        REQUIRE(loop != nullptr);
        REQUIRE(loop->loop_role() & elrAeroWing);
        check_closed(*loop);
        // Every planned stiffener is built, rooted exactly on its site.
        std::vector<coord_t> roots, planned;
        for (const ExtrusionPath *fin : fins_of(*loop)) roots.push_back(fin->last_point().x());
        coord_t main = 0;
        for (const AeroWing::StiffenerSite &site : layer->aero_wing_sites) {
            planned.push_back(site.x);
            if (site.priority == AeroWing::main_stiffener_priority) main = site.x;
        }
        std::sort(roots.begin(), roots.end());
        std::sort(planned.begin(), planned.end());
        REQUIRE(roots == planned);
        REQUIRE(main != 0);
        if (layer->id() > 2)
            REQUIRE(std::abs(unscale<double>(main - previous_main)) <= layer->height + 1e-5);
        previous_main = main;
    }
    REQUIRE(spiral_layers > 90);

    // Every automatic placement setting regenerates the walls, and so does
    // switching back to a manual grid.
    for (const std::string &key : {"aero_wing_max_stiffener_tilt", "aero_wing_diagonal_stiffener_angle", "aero_wing_stiffener_layout",
                                   "aero_wing_diagonal_stiffener_spacing", "aero_wing_lightening_holes",
                                   "aero_wing_rod_hole_stiffeners", "aero_wing_bond_stiffeners", "manual grid"}) {
        if (key == "aero_wing_max_stiffener_tilt" || key == "aero_wing_diagonal_stiffener_angle" ||
            key == "aero_wing_diagonal_stiffener_spacing")
            config.set_key_value(key, new ConfigOptionFloat(30.));
        else if (key == "aero_wing_stiffener_layout")
            config.set_key_value(key, new ConfigOptionEnum<AeroWingStiffenerLayout>(awslTriangular));
        else if (key == "manual grid")
            config.set_key_value("aero_wing_stiffener_layout", new ConfigOptionEnum<AeroWingStiffenerLayout>(awslManual));
        else
            config.set_key_value(key, new ConfigOptionBool(!config.opt_bool(key)));
        print.apply(model, config);
        REQUIRE_FALSE(print.objects().front()->is_step_done(posPerimeters));
        print.process();
    }
    for (const Layer *layer : print.objects().front()->layers())
        REQUIRE(layer->aero_wing_sites.empty());
}

TEST_CASE("AeroWing ties a hole close to the wall below it with a short bridge", "[AeroWing]")
{
    // The hole wall runs 1.4 mm above the skin's centre line: too close for an
    // ordinary fin of three line widths, but a tie only bridges the gap.
    ExtrusionLoop outer = make_loop(rectangle(60, 40));
    Polygon polygon = rectangle(4, 4);
    polygon.translate(Point(scale_(15.), scale_(1.4)));
    polygon.make_clockwise();
    std::vector<ExtrusionLoop> holes {make_loop(polygon)};
    holes.back().set_loop_role(elrPerimeterHole);
    const double width = outer.paths.front().width;
    const double spacing = Flow::rounded_rectangle_extrusion_spacing(width, outer.paths.front().height);
    AeroWing::StiffenerLayout layout;
    layout.bond_tips = true;
    // An ordinary stiffener under the same hole does not fit.
    layout.sites.push_back({scaled_mm(15.9), 2});
    std::vector<ExtrusionLoop> untied_holes = holes;
    ExtrusionLoop untied = outer;
    REQUIRE(AeroWing::connect_holes(untied, untied_holes, layout));
    REQUIRE(fins_of(untied).empty());
    layout.tie_holes = true;
    REQUIRE(AeroWing::connect_holes(outer, holes, layout));
    check_closed(outer);
    const auto fins = fins_of(outer);
    REQUIRE(fins.size() == 1);
    REQUIRE(fins.front()->last_point().x() == scaled_mm(17.));
    coord_t tip = fins.front()->first_point().y();
    for (const Point &point : fins.front()->polyline.points) tip = std::max(tip, point.y());
    REQUIRE(unscale<double>(tip) == Approx(1.4 - spacing).margin(1e-5));
    REQUIRE(unscale<double>(tip) < 3. * width);
}

TEST_CASE("AeroWing plans stiffeners in the frame set by the stiffener orientation", "[AeroWing]")
{
    // The same tapered wing, turned so that its thickness runs along -X: an
    // orientation of +90 degrees points the fins along -X, back in the plan frame.
    std::vector<ExPolygon> sections, turned;
    std::vector<double> z;
    for (int layer = 0; layer < 200; ++layer) {
        z.push_back(0.2 * (layer + 1));
        sections.emplace_back(naca_section(0.3 * z.back(), 100. - 0.4 * z.back(), 0.12));
        turned.push_back(sections.back());
        turned.back().rotate(PI / 2.);
    }
    AeroWing::AutoStiffenerParams params;
    const auto expected = AeroWing::plan_stiffeners(sections, z, params);
    params.orientation_degrees = 90.;
    const auto sites = AeroWing::plan_stiffeners(turned, z, params);
    REQUIRE(sites.size() == expected.size());
    for (size_t i = 0; i < sites.size(); ++i) {
        REQUIRE(sites[i].size() == expected[i].size());
        for (size_t k = 0; k < sites[i].size(); ++k) {
            REQUIRE(sites[i][k].priority == expected[i][k].priority);
            REQUIRE(unscale<double>(sites[i][k].x - expected[i][k].x) == Approx(0.).margin(1e-3));
        }
    }
    // And the generator builds a fin at every planned site of the turned section.
    const ExPolygon &section = turned[100];
    ExtrusionLoop loop = make_loop(section.contour);
    AeroWing::StiffenerLayout layout;
    layout.sites = sites[100];
    layout.bond_tips = true;
    REQUIRE(AeroWing::add_stiffeners(loop, layout, 0., 0, 90.));
    check_closed(loop);
    REQUIRE(fins_of(loop).size() == sites[100].size());
}

TEST_CASE("AeroWing hangs a second stub across a lightening hole", "[AeroWing]")
{
    const bool clockwise = GENERATE(false, true);
    Polygon polygon = rectangle(100, 20);
    if (clockwise) polygon.reverse();
    ExtrusionLoop loop = make_loop(polygon);
    const double width   = loop.paths.front().width;
    const double spacing = Flow::rounded_rectangle_extrusion_spacing(width, loop.paths.front().height);
    AeroWing::StiffenerLayout layout;
    layout.bond_tips = true;
    AeroWing::StiffenerSite site {scaled_mm(40.), 1};
    site.hole_bottom = scaled_mm(6.);
    site.hole_top    = scaled_mm(13.);
    layout.sites     = {site, {scaled_mm(70.), 1}};
    REQUIRE(AeroWing::add_stiffeners(loop, layout));
    check_closed(loop);
    polygon.make_counter_clockwise();
    const auto fins = fins_of(loop);
    REQUIRE(fins.size() == 3);
    const ExtrusionPath *rising = nullptr, *hanging = nullptr, *full = nullptr;
    for (const ExtrusionPath *fin : fins) {
        REQUIRE(diff_pl(fin->polyline, offset(polygon, 2.f)).empty());
        BoundingBox box = get_extents(fin->polyline);
        if (box.max.y() > scaled_mm(19.)) {
            // The stub hangs from the far skin, one width below which the root lies.
            if (box.min.y() > scaled_mm(1.)) hanging = fin; else full = fin;
        } else
            rising = fin;
    }
    REQUIRE(rising != nullptr);
    REQUIRE(hanging != nullptr);
    REQUIRE(full != nullptr);
    // The stub below rises to the bottom of the hole, the one above hangs down to
    // its top: their tips are free, never bonded.
    REQUIRE(get_extents(rising->polyline).max.y() == scaled_mm(6.));
    REQUIRE(get_extents(hanging->polyline).min.y() == scaled_mm(13.));
    // Both pass along the same two lanes, as the stiffener does above and below
    // the hole. Their first point is where they leave the skin.
    auto lanes = [](const ExtrusionPath *fin) {
        return get_extents(Points(fin->polyline.points.begin() + 1, fin->polyline.points.end()));
    };
    REQUIRE(std::abs(lanes(rising).min.x() - lanes(hanging).min.x()) <= 2);
    REQUIRE(std::abs(lanes(rising).max.x() - lanes(hanging).max.x()) <= 2);
    REQUIRE(rising->last_point().x() == scaled_mm(40.));
    // The other stiffener still bonds to the far wall.
    REQUIRE(tip_clearance(*full, polygon) == Approx(spacing).margin(0.002));
}

TEST_CASE("AeroWing prints a stiffener layer solid where its hole does not fit", "[AeroWing]")
{
    ExtrusionLoop loop = make_loop(rectangle(100, 20));
    AeroWing::StiffenerLayout layout;
    layout.bond_tips = true;
    AeroWing::StiffenerSite site {scaled_mm(40.), 1};
    SECTION("stub below too short") {
        site.hole_bottom = scaled_mm(0.5);
        site.hole_top    = scaled_mm(10.);
    }
    SECTION("stub above too short") {
        site.hole_bottom = scaled_mm(8.);
        site.hole_top    = scaled_mm(19.5);
    }
    layout.sites = {site};
    REQUIRE(AeroWing::add_stiffeners(loop, layout));
    check_closed(loop);
    const auto fins = fins_of(loop);
    REQUIRE(fins.size() == 1);
    REQUIRE(get_extents(fins.front()->polyline).max.y() > scaled_mm(19.));
    REQUIRE(get_extents(fins.front()->polyline).min.y() <= scaled_mm(0.5));
}

namespace {
// A swept, tapered wing with a hinge 20 mm in front of its trailing edge: the
// leading edge sweeps back ever faster toward the tip, as on a rounded planform,
// until the thickest station of the part in front of the hinge nears the hinge.
std::vector<ExPolygon> hinged_wing(const std::vector<double> &z, double span)
{
    std::vector<ExPolygon> sections;
    for (double height : z) {
        const double u = height / span, leading_edge = 85. * u * u, trailing_edge = 120.;
        const double hinge = trailing_edge - 20.;
        const Polygon airfoil = naca_section(leading_edge, trailing_edge - leading_edge, 0.12);
        const Polygons notches {
            Polygon {{scale_(hinge), scale_(0.25)}, {scale_(hinge + 1.5), scale_(20.)}, {scale_(hinge - 1.5), scale_(20.)}},
            Polygon {{scale_(hinge), scale_(-0.25)}, {scale_(hinge - 1.5), scale_(-20.)}, {scale_(hinge + 1.5), scale_(-20.)}}};
        ExPolygons hinged = diff_ex(Polygons{airfoil}, notches);
        REQUIRE(hinged.size() == 1);
        sections.push_back(hinged.front());
    }
    return sections;
}
}

TEST_CASE("AeroWing turns the main stiffener smoothly toward a swept tip", "[AeroWing]")
{
    std::vector<double> z;
    for (int layer = 0; layer < 500; ++layer) z.push_back(0.2 * (layer + 1));
    const auto sections = hinged_wing(z, 100.);
    AeroWing::AutoStiffenerParams params;
    const auto sites = AeroWing::plan_stiffeners(sections, z, params);
    // The main stiffener of the part in front of the hinge.
    std::vector<double> main_x, main_z;
    for (size_t i = 0; i < sites.size(); ++i)
        for (const AeroWing::StiffenerSite &site : sites[i])
            if (site.priority == AeroWing::main_stiffener_priority && unscale<double>(site.x) < 98.) {
                main_x.push_back(unscale<double>(site.x));
                main_z.push_back(z[i]);
            }
    REQUIRE(main_x.size() > 400);
    // It follows the thickest station aft as the section shrinks...
    REQUIRE(main_x.back() - main_x.front() > 15.);
    for (size_t k = 1; k < main_x.size(); ++k) {
        REQUIRE(main_z[k] - main_z[k - 1] == Approx(0.2));
        // ...within the tilt limit...
        REQUIRE(std::abs(main_x[k] - main_x[k - 1]) <= 0.2 + 1e-5);
        // ...and without holding still and then jumping on: its tilt changes gradually.
        if (k > 1)
            REQUIRE(std::abs((main_x[k] - main_x[k - 1]) - (main_x[k - 1] - main_x[k - 2])) < 0.01);
    }
}

TEST_CASE("AeroWing lays diagonal stiffeners across the main part only", "[AeroWing]")
{
    std::vector<double> z;
    for (int layer = 0; layer < 400; ++layer) z.push_back(0.2 * (layer + 1));
    const auto sections = hinged_wing(z, 100.);
    const double angle = GENERATE(45., 30.);
    AeroWing::AutoStiffenerParams params;
    params.pattern                = AeroWing::StiffenerPattern::Diagonal;
    params.diagonal_angle_degrees = angle;
    params.diagonal_spacing_mm    = 25.;
    const auto sites = AeroWing::plan_stiffeners(sections, z, params);
    const double hinge = 100., shift = 0.2 * std::tan(angle * PI / 180.);
    size_t rising = 0, falling = 0, spanwise = 0;
    for (size_t i = 0; i < sites.size(); ++i) {
        size_t flap = 0, main = 0;
        std::vector<double> diagonal;
        for (const AeroWing::StiffenerSite &site : sites[i]) {
            const double x = unscale<double>(site.x);
            if (x > hinge) {
                // The control surface gets a single spanwise stiffener.
                REQUIRE(site.priority == AeroWing::main_stiffener_priority);
                ++flap;
                continue;
            }
            if (site.priority == AeroWing::main_stiffener_priority) ++main;
            else if (site.priority == AeroWing::spanwise_stiffener_priority) ++spanwise;
            else {
                REQUIRE(site.priority == AeroWing::diagonal_stiffener_priority);
                diagonal.push_back(x);
                // Straight lines at plus or minus the angle.
                if (i + 1 < sites.size()) {
                    bool continued = false;
                    for (const AeroWing::StiffenerSite &above : sites[i + 1]) {
                        if (above.priority != AeroWing::diagonal_stiffener_priority) continue;
                        const double step = unscale<double>(above.x) - x;
                        if (std::abs(step - shift) < 1e-3) { ++rising; continued = true; }
                        if (std::abs(step + shift) < 1e-3) { ++falling; continued = true; }
                    }
                    (void)continued;
                }
            }
        }
        REQUIRE(flap == 1);
        REQUIRE(main == 1);
        // Parallel diagonals are the spacing apart, measured perpendicular to them:
        // no line is missing between two others. Crossing lines meet at one X.
        std::sort(diagonal.begin(), diagonal.end());
        for (size_t k = 1; k < diagonal.size(); ++k)
            REQUIRE(diagonal[k] - diagonal[k - 1] < params.diagonal_spacing_mm / std::cos(angle * PI / 180.) + 1e-3);
    }
    REQUIRE(spanwise == 0);
    REQUIRE(rising > 500);
    REQUIRE(falling > 500);

    // Each diagonal runs right up to the leading edge and the hinge: a line only
    // ends, going up or down, where its next station has no room for a fin.
    const double width = params.line_width_mm;
    auto diagonals = [&sites](size_t i) {
        std::vector<double> xs;
        for (const AeroWing::StiffenerSite &site : sites[i])
            if (site.priority == AeroWing::diagonal_stiffener_priority) xs.push_back(unscale<double>(site.x));
        return xs;
    };
    size_t leading_edge_ends = 0, hinge_ends = 0;
    for (size_t i = 0; i < sites.size(); ++i)
        for (double x : diagonals(i))
            for (size_t next : {i - 1, i + 1}) {
                if (next >= sites.size()) continue;
                const std::vector<double> xs = diagonals(next);
                if (std::any_of(xs.begin(), xs.end(), [&](double other) {
                        return std::abs(std::abs(other - x) - shift) < 1e-3; }))
                    continue;
                ++(x > hinge - 5. ? hinge_ends : leading_edge_ends);
                const Polygon &contour = sections[next].contour;
                REQUIRE(std::min(fin_room(contour, x + shift, width), fin_room(contour, x - shift, width)) < 5. * width + 0.02);
            }
    CAPTURE(leading_edge_ends, hinge_ends);
    REQUIRE(leading_edge_ends >= 3);
    REQUIRE(hinge_ends >= 3);
}

TEST_CASE("AeroWing lets a rod stand in for nearby spanwise stiffeners", "[AeroWing]")
{
    // A 6 mm rod tunnel 4 mm in front of the thickest station of a straight wing, up to 30 mm.
    const Polygon airfoil = naca_section(0., 120., 0.12);
    // Its bottom well above the skin below, or too close to it for a tie.
    const bool   tied = GENERATE(true, false);
    double       low  = std::numeric_limits<double>::infinity();
    for (size_t i = 0; i < airfoil.points.size(); ++i) {
        const Vec2d a = unscaled(airfoil.points[i]), b = unscaled(airfoil.points[(i + 1) % airfoil.points.size()]);
        if ((a.x() <= 32. && 32. < b.x()) || (b.x() <= 32. && 32. < a.x()))
            low = std::min(low, a.y() + (32. - a.x()) / (b.x() - a.x()) * (b.y() - a.y()));
    }
    const double centre = tied ? 0.5 : low + 1.2 + 3.;
    std::vector<double> z;
    std::vector<ExPolygon> sections;
    for (int layer = 0; layer < 250; ++layer) {
        z.push_back(0.2 * (layer + 1));
        ExPolygon section(airfoil);
        if (z.back() < 30.) {
            Polygon rod;
            for (int k = 0; k < 48; ++k)
                rod.points.emplace_back(scale_(32. + 3. * std::cos(2. * PI * k / 48.)), scale_(centre + 3. * std::sin(2. * PI * k / 48.)));
            rod.make_clockwise();
            section.holes.push_back(std::move(rod));
        }
        sections.push_back(std::move(section));
    }
    AeroWing::AutoStiffenerParams params;
    params.rod_holes = GENERATE(false, true);
    const auto sites = AeroWing::plan_stiffeners(sections, z, params);
    size_t main_beside_rod = 0, main_above_rod = 0;
    for (size_t i = 0; i < sites.size(); ++i)
        for (const AeroWing::StiffenerSite &site : sites[i]) {
            const double x = unscale<double>(site.x);
            // Nothing is planned under the rod, where no fin fits.
            if (z[i] < 30.) REQUIRE(std::abs(x - 32.) > 3.);
            if (site.priority != AeroWing::main_stiffener_priority) continue;
            REQUIRE(x == Approx(36.).margin(2.5));
            (z[i] < 30. ? main_beside_rod : main_above_rod) += 1;
        }
    // Where the rod joins both skins, it stands in for the main stiffener, which
    // continues above it. A rod too close to the skin below for a tie does not.
    REQUIRE(main_above_rod > 90);
    if (params.rod_holes && tied)
        REQUIRE(main_beside_rod == 0);
    else
        REQUIRE(main_beside_rod > 100);
}

TEST_CASE("AeroWing cuts printable lightening holes into diagonal stiffeners only", "[AeroWing]")
{
    std::vector<double> z;
    for (int layer = 0; layer < 300; ++layer) z.push_back(0.2 * (layer + 1));
    // A thick straight wing: 20 mm at 30% of the chord.
    std::vector<ExPolygon> sections(z.size(), ExPolygon(naca_section(0., 170., 0.12)));
    AeroWing::AutoStiffenerParams params;
    params.pattern = GENERATE(AeroWing::StiffenerPattern::Diagonal, AeroWing::StiffenerPattern::Triangular,
                              AeroWing::StiffenerPattern::Spanwise);
    params.lightening_holes = true;
    const auto sites = AeroWing::plan_stiffeners(sections, z, params);
    const double width = params.line_width_mm, layer_height = 0.2;
    const Polygon &contour = sections.front().contour;
    auto walls = [&contour](double x) {
        std::vector<double> ys;
        for (size_t i = 0; i < contour.points.size(); ++i) {
            const Vec2d a = unscaled(contour.points[i]), b = unscaled(contour.points[(i + 1) % contour.points.size()]);
            if ((a.x() <= x && x < b.x()) || (b.x() <= x && x < a.x()))
                ys.push_back(a.y() + (x - a.x()) / (b.x() - a.x()) * (b.y() - a.y()));
        }
        std::sort(ys.begin(), ys.end());
        return std::make_pair(ys.front(), ys.back());
    };
    // Every hole followed up through its layers, as the width on each one.
    struct Hole { double x; double bottom; double top; std::vector<double> widths; };
    std::vector<Hole> open, closed;
    size_t holed = 0, at_flange = 0;
    for (size_t i = 0; i < sites.size(); ++i) {
        std::vector<Hole> here;
        for (const AeroWing::StiffenerSite &site : sites[i]) {
            if (!site.has_hole()) continue;
            ++holed;
            // Spanwise stiffeners, including the main one, stay solid.
            REQUIRE(site.priority == AeroWing::diagonal_stiffener_priority);
            const double x = unscale<double>(site.x);
            const double bottom = unscale<double>(site.hole_bottom), top = unscale<double>(site.hole_top);
            const auto [low, high] = walls(x);
            // Each stub keeps a flange along its skin, a little longer than the
            // shortest stub that is built, and the hole is worth cutting.
            const double flange = std::max(3.25 * width, 0.1 * (high - low - width));
            REQUIRE(bottom - (low + 0.5 * width) >= flange - 1e-3);
            REQUIRE((high - 0.5 * width) - top >= flange - 1e-3);
            REQUIRE(top - bottom >= 2. * width - 1e-3);
            if (bottom - (low + 0.5 * width) < flange + 0.01) ++at_flange;
            // Stiffeners stay solid where they cross.
            for (const AeroWing::StiffenerSite &other : sites[i])
                if (&other != &site) REQUIRE(std::abs(unscale<double>(other.x) - x) >= 5. * width - 1e-3);
            auto continued = std::find_if(open.begin(), open.end(), [x](const Hole &hole) { return std::abs(hole.x - x) < 0.5; });
            Hole hole = continued == open.end() ? Hole{} : std::move(*continued);
            if (continued != open.end()) {
                // A hole closes by at most one layer height per layer on each side,
                // so each layer of a stub is supported by the one below.
                REQUIRE(bottom - hole.bottom <= layer_height + 1e-3);
                REQUIRE(hole.top - top <= layer_height + 1e-3);
                open.erase(continued);
            }
            hole.x = x;
            hole.bottom = bottom;
            hole.top = top;
            hole.widths.push_back(top - bottom);
            here.push_back(std::move(hole));
        }
        for (Hole &hole : open) closed.push_back(std::move(hole));
        open = std::move(here);
    }
    for (Hole &hole : open) closed.push_back(std::move(hole));
    if (params.pattern == AeroWing::StiffenerPattern::Spanwise) {
        REQUIRE(holed == 0);
        return;
    }
    REQUIRE(holed > 500);
    // The stubs are as short as their flanges allow where the holes are widest.
    CAPTURE(at_flange, holed);
    REQUIRE(at_flange > 20);
    // Egg-shaped holes: rounded at the bottom, where they open faster than they
    // may close, and drawn to a point at the top, where the full stiffener above
    // spans at most a width and a layer height on either side.
    size_t rounded = 0;
    for (const Hole &hole : closed) {
        REQUIRE(hole.widths.size() >= 2);
        if (hole.widths[1] - hole.widths[0] > 2. * layer_height + 1e-3) ++rounded;
        REQUIRE(hole.widths.back() <= 2. * (width + layer_height) + 1e-3);
    }
    CAPTURE(rounded, closed.size());
    REQUIRE(2 * rounded > closed.size());
}

TEST_CASE("AeroWing spaces spanwise and diagonal stiffeners independently", "[AeroWing]")
{
    std::vector<double> z;
    for (int layer = 0; layer < 200; ++layer) z.push_back(0.2 * (layer + 1));
    std::vector<ExPolygon> sections(z.size(), ExPolygon(naca_section(0., 170., 0.12)));
    auto plan = [&](double spacing, double diagonal_spacing, int priority) {
        AeroWing::AutoStiffenerParams params;
        params.pattern             = AeroWing::StiffenerPattern::Triangular;
        params.spacing_mm          = spacing;
        params.diagonal_spacing_mm = diagonal_spacing;
        std::vector<std::vector<coord_t>> xs;
        for (const auto &layer : AeroWing::plan_stiffeners(sections, z, params)) {
            xs.emplace_back();
            for (const AeroWing::StiffenerSite &site : layer)
                if ((site.priority == AeroWing::diagonal_stiffener_priority) == (priority == AeroWing::diagonal_stiffener_priority))
                    xs.back().push_back(site.x);
            std::sort(xs.back().begin(), xs.back().end());
        }
        return xs;
    };
    auto count = [](const std::vector<std::vector<coord_t>> &xs) {
        size_t n = 0;
        for (const auto &layer : xs) n += layer.size();
        return n;
    };
    // Within a micrometre: the soft bounds of the main stiffener, where the
    // diagonals start, round off over a tenth of the spanwise spacing.
    auto same = [](const std::vector<std::vector<coord_t>> &a, const std::vector<std::vector<coord_t>> &b) {
        if (a.size() != b.size()) return false;
        for (size_t i = 0; i < a.size(); ++i) {
            if (a[i].size() != b[i].size()) return false;
            for (size_t k = 0; k < a[i].size(); ++k)
                if (std::abs(a[i][k] - b[i][k]) > scaled_mm(0.001)) return false;
        }
        return true;
    };
    const int diagonal = AeroWing::diagonal_stiffener_priority, spanwise = AeroWing::spanwise_stiffener_priority;
    // The spanwise spacing moves only the spanwise stiffeners...
    REQUIRE(same(plan(15., 30., diagonal), plan(30., 30., diagonal)));
    REQUIRE(count(plan(15., 30., spanwise)) > count(plan(30., 30., spanwise)));
    // ...and the diagonal spacing only the diagonal ones.
    REQUIRE(same(plan(15., 30., spanwise), plan(15., 20., spanwise)));
    REQUIRE(count(plan(15., 20., diagonal)) > count(plan(15., 30., diagonal)));
}

TEST_CASE("AeroWing builds a sliced wing with diagonal stiffeners and lightening holes", "[AeroWing]")
{
    Model model;
    ModelObject *object = model.add_object();
    object->add_volume(make_wing(90., 70., 30., 0.3, 0.16));
    object->add_instance();
    object->ensure_on_bed();
    DynamicPrintConfig config = test_config();
    config.set_key_value("spiral_mode", new ConfigOptionBool(true));
    config.set_key_value("aero_wing_mode", new ConfigOptionBool(true));
    config.set_key_value("aero_wing_stiffener_layout", new ConfigOptionEnum<AeroWingStiffenerLayout>(awslDiagonal));
    config.set_key_value("aero_wing_lightening_holes", new ConfigOptionBool(true));
    config.set_key_value("aero_wing_diagonal_stiffener_spacing", new ConfigOptionFloat(15.));
    config.set_key_value("wall_loops", new ConfigOptionInt(1));
    config.set_key_value("bottom_shell_layers", new ConfigOptionInt(2));
    config.set_key_value("bottom_shell_thickness", new ConfigOptionFloat(0.));
    config.set_key_value("top_shell_layers", new ConfigOptionInt(0));
    config.set_key_value("sparse_infill_density", new ConfigOptionPercent(0.));
    config.set_key_value("detect_overhang_wall", new ConfigOptionBool(false));
    config.set_key_value("detect_thin_wall", new ConfigOptionBool(false));
    config.set_key_value("enable_prime_tower", new ConfigOptionBool(false));
    config.set_key_value("brim_type", new ConfigOptionEnum<BrimType>(btNoBrim));
    config.set_key_value("skirt_loops", new ConfigOptionInt(0));
    Print print;
    print.set_status_silent();
    print.set_no_check_flag(true);
    print.auto_assign_extruders(object);
    print.apply(model, config);
    print.process();
    size_t diagonal = 0, stubs = 0;
    for (const Layer *layer : print.objects().front()->layers()) {
        if (layer->id() < 2) continue;
        const auto perimeters = layer->regions().front()->perimeters.flatten();
        REQUIRE(perimeters.items_count() == 1);
        const auto *loop = dynamic_cast<const ExtrusionLoop *>(perimeters.entities.front());
        REQUIRE(loop != nullptr);
        check_closed(*loop);
        const double spacing = scale_(Flow::rounded_rectangle_extrusion_spacing(loop->paths.front().width, loop->paths.front().height));
        for (const ExtrusionPath *fin : fins_of(*loop)) {
            // Every fin rises from a planned site, or hangs above one across its hole.
            const auto site = std::find_if(layer->aero_wing_sites.begin(), layer->aero_wing_sites.end(),
                [&](const AeroWing::StiffenerSite &s) {
                    return fin->last_point().x() == s.x ||
                           (s.has_hole() && std::abs(double(fin->last_point().x()) - (double(s.x) - spacing)) <= 1.);
                });
            REQUIRE(site != layer->aero_wing_sites.end());
            if (site->has_hole()) REQUIRE(site->priority == AeroWing::diagonal_stiffener_priority);
            if (fin->last_point().x() != site->x) ++stubs;
            if (site->priority == AeroWing::diagonal_stiffener_priority) ++diagonal;
        }
    }
    REQUIRE(diagonal > 300);
    REQUIRE(stubs > 50);
}

namespace {
// A circle as a polygon, counter-clockwise.
Polygon circle(double x, double y, double radius, int segments = 72)
{
    Polygon polygon;
    for (int i = 0; i < segments; ++i)
        polygon.points.emplace_back(scale_(x + radius * std::cos(2. * PI * i / segments)),
                                    scale_(y + radius * std::sin(2. * PI * i / segments)));
    return polygon;
}

Polygon box(double x0, double y0, double x1, double y1)
{
    return Polygon {{scale_(x0), scale_(y0)}, {scale_(x1), scale_(y0)}, {scale_(x1), scale_(y1)}, {scale_(x0), scale_(y1)}};
}
}

TEST_CASE("AeroWing joins a servo cover's socket to both walls", "[AeroWing]")
{
    // A socket 1.5 mm from both skins: closer than an ordinary fin fits.
    ExtrusionLoop outer = make_loop(rectangle(40, 9));
    Polygon socket = box(10., 1.5, 30., 7.5);
    socket.make_clockwise();
    std::vector<ExtrusionLoop> holes {make_loop(socket)};
    holes.front().set_loop_role(elrPerimeterHole);
    ExPolygon material(outer.polygon());
    material.holes.push_back(socket);
    const double width   = outer.paths.front().width;
    const double spacing = Flow::rounded_rectangle_extrusion_spacing(width, outer.paths.front().height);
    REQUIRE(1.5 - spacing < 3. * width);
    AeroWing::StiffenerLayout layout;
    layout.bond_tips = true;
    for (const double x : {14., 18., 24.}) {
        AeroWing::StiffenerSite site {scaled_mm(x), AeroWing::servo_cover_priority};
        site.both_walls = true;
        layout.sites.push_back(site);
    }
    // An ordinary stiffener does not fit there.
    layout.sites.push_back({scaled_mm(27.), AeroWing::spanwise_stiffener_priority});
    REQUIRE(AeroWing::connect_holes(outer, holes, layout));
    check_closed(outer);
    std::vector<const ExtrusionPath *> rising, hanging;
    for (const ExtrusionPath *fin : fins_of(outer)) {
        REQUIRE(diff_pl(fin->polyline, offset(material, 2.f)).empty());
        // The middle of the rounded tip lies above the root of a rising fin.
        (fin->polyline.points[8].y() > fin->last_point().y() ? rising : hanging).push_back(fin);
    }
    REQUIRE(rising.size() == 3);
    REQUIRE(hanging.size() == 3);
    auto by_x = [](const ExtrusionPath *a, const ExtrusionPath *b) { return a->last_point().x() < b->last_point().x(); };
    std::sort(rising.begin(), rising.end(), by_x);
    std::sort(hanging.begin(), hanging.end(), by_x);
    for (size_t i = 0; i < 3; ++i) {
        REQUIRE(rising[i]->last_point() == Point(layout.sites[i].x, 0));
        // The fin hanging from the far skin runs along the same two lanes, its
        // root one spacing before the site.
        REQUIRE(hanging[i]->last_point().y() == scaled_mm(9.));
        REQUIRE(std::abs(hanging[i]->last_point().x() - (layout.sites[i].x - scale_(spacing))) <= 2.);
        // Each one is bonded to the socket wall.
        REQUIRE(unscale<double>(get_extents(rising[i]->polyline).max.y()) == Approx(1.5 - spacing).margin(1e-5));
        REQUIRE(unscale<double>(get_extents(hanging[i]->polyline).min.y()) == Approx(7.5 + spacing).margin(1e-5));
    }
}

TEST_CASE("AeroWing keeps a servo cover's ranges to its own stiffeners", "[AeroWing]")
{
    ExtrusionLoop loop = make_loop(rectangle(100, 20));
    const double spacing = Flow::rounded_rectangle_extrusion_spacing(loop.paths.front().width, loop.paths.front().height);
    AeroWing::StiffenerLayout layout;
    layout.grids    = {{10., 0.}};
    layout.reserved = {{scaled_mm(35.), scaled_mm(65.)}};
    AeroWing::StiffenerSite cover {scaled_mm(50.), AeroWing::servo_cover_priority};
    cover.both_walls = true;
    // A fin's outward pass runs one spacing before its site: the second site
    // touches the range, the third does not.
    layout.sites = {cover, {scaled_mm(45.), AeroWing::main_stiffener_priority},
                    {scaled_mm(65. + 0.5 * spacing), AeroWing::spanwise_stiffener_priority},
                    {scaled_mm(65. + 1.5 * spacing), AeroWing::diagonal_stiffener_priority}};
    REQUIRE(AeroWing::add_stiffeners(loop, layout));
    check_closed(loop);
    std::vector<coord_t> roots;
    for (const ExtrusionPath *fin : fins_of(loop)) roots.push_back(fin->last_point().x());
    std::sort(roots.begin(), roots.end());
    REQUIRE(roots == std::vector<coord_t>{scaled_mm(10.), scaled_mm(20.), scaled_mm(30.), scaled_mm(50.),
                                          scaled_mm(65. + 1.5 * spacing), scaled_mm(70.), scaled_mm(80.), scaled_mm(90.)});
}

namespace {
// A wing with a servo cover at its root, as on OnePieceWingTipLeft_v6: a NACA
// 0012 section of 120 mm chord, hinged at 84 mm. Below `cover_top`, a cover
// turns about the hinge axis: a cylinder 6 mm in radius blended into a box up
// to 100 mm, around a socket for the servo horn up to `socket_top` (4 mm around
// the axis, up to 98 mm). Above it, notches leave a 0.5 mm living hinge. Their
// bottoms are flat, 0.6 mm wide: the offset of a wall with mitred corners
// would cut a neck between sharp tips.
constexpr double cover_hinge = 84., cover_radius = 6.;
ExPolygon cover_section(double z, double cover_top = 7., double socket_top = 5.)
{
    const Polygon airfoil = naca_section(0., 120., 0.12);
    ExPolygons shape;
    if (z >= cover_top) {
        const double h = cover_hinge;
        shape = diff_ex(Polygons{airfoil},
                        Polygons{box(h - 0.3, 0.25, h + 0.3, 1.) , Polygon{{scale_(h - 0.3), scale_(0.5)}, {scale_(h + 0.3), scale_(0.5)},
                                                                          {scale_(h + 3.), scale_(8.)}, {scale_(h - 3.), scale_(8.)}},
                                 box(h - 0.3, -1., h + 0.3, -0.25), Polygon{{scale_(h + 0.3), scale_(-0.5)}, {scale_(h - 0.3), scale_(-0.5)},
                                                                            {scale_(h - 3.), scale_(-8.)}, {scale_(h + 3.), scale_(-8.)}}});
    } else {
        shape = union_ex(Polygons{airfoil, circle(cover_hinge, 0., cover_radius), box(cover_hinge, -cover_radius, 100., cover_radius)});
        if (z < socket_top)
            shape = diff_ex(shape, union_(Polygons{circle(cover_hinge, 0., 4.), box(cover_hinge, -4., 98., 4.)}));
    }
    REQUIRE(shape.size() == 1);
    return shape.front();
}

// A prism of `shape` from z0 to z1 (mm).
indexed_triangle_set prism(const ExPolygon &shape, double z0, double z1)
{
    Pointf3s triangles = triangulate_expolygon_3d(shape, z0, NORMALS_DOWN);
    append(triangles, triangulate_expolygon_3d(shape, z1, NORMALS_UP));
    // Contours run counter-clockwise and holes clockwise: material lies on the
    // left of every edge, so these sides face out of it.
    for (const Polygon &polygon : to_polygons(shape))
        for (size_t i = 0; i < polygon.points.size(); ++i) {
            const Vec2d a = unscaled(polygon.points[i]), b = unscaled(polygon.points[(i + 1) % polygon.points.size()]);
            for (const auto &[p, z] : {std::pair{a, z0}, std::pair{b, z0}, std::pair{b, z1},
                                       std::pair{a, z0}, std::pair{b, z1}, std::pair{a, z1}})
                triangles.emplace_back(p.x(), p.y(), z);
        }
    indexed_triangle_set its;
    its_merge(its, triangles);
    its_merge_vertices(its);
    return its;
}
}

TEST_CASE("AeroWing finds a servo cover below the start of a hinge", "[AeroWing]")
{
    std::vector<double> z;
    std::vector<ExPolygon> sections;
    for (int layer = 0; layer < 200; ++layer) {
        z.push_back(0.2 * layer + 0.1);
        sections.push_back(cover_section(z.back()));
    }
    AeroWing::AutoStiffenerParams params;
    const double width = params.line_width_mm;
    const AeroWing::ServoCover cover = AeroWing::plan_servo_cover(sections, z, params);
    REQUIRE(cover.found);
    REQUIRE(z[cover.top_layer] == Approx(7.1));
    REQUIRE(cover.side == 1);
    REQUIRE(cover.hinge_x == Approx(cover_hinge).margin(0.02));
    REQUIRE(cover.hinge_y == Approx(0.).margin(0.02));
    REQUIRE(cover.radius == Approx(cover_radius).margin(0.01));
    const double cut = cover.hinge_x - cover.radius - 2.5 * width;
    for (size_t i = 0; i < z.size(); ++i) {
        INFO("layer " << i << " at z = " << z[i]);
        const AeroWing::ServoCoverLayer &layer = cover.layers[i];
        if (!(z[i] - z[cover.top_layer] < 5. - EPSILON)) {
            REQUIRE(layer.sites.empty());
            REQUIRE(layer.reserved.empty());
            continue;
        }
        // The cover, and the wing in front of the hinge right above it, keep
        // clear from the cut in front of the cover...
        REQUIRE(layer.reserved.size() == 1);
        const bool cut_band = z[i] < z[cover.top_layer] || z[i] - z[cover.top_layer] < 2.5 * width;
        REQUIRE(unscale<double>(layer.reserved.front().first) == Approx(cut_band ? cut : cover.hinge_x).margin(1e-5));
        REQUIRE(unscale<double>(layer.reserved.front().second) > 119.);
        // ...and stiffeners every five line widths behind the hinge reach both walls.
        REQUIRE(layer.sites.size() > 5);
        for (size_t k = 0; k < layer.sites.size(); ++k) {
            REQUIRE(layer.sites[k].priority == AeroWing::servo_cover_priority);
            REQUIRE(layer.sites[k].both_walls);
            REQUIRE(unscale<double>(layer.sites[k].x) == Approx(cover.hinge_x + 2. * width + 5. * width * k).margin(1e-5));
        }
    }
}

TEST_CASE("AeroWing finds no servo cover without a root joined below the hinge", "[AeroWing]")
{
    std::vector<double> z;
    for (int layer = 0; layer < 200; ++layer) z.push_back(0.2 * layer + 0.1);
    std::vector<ExPolygon> sections;
    SECTION("hinged from the first layer") {
        sections = hinged_wing(z, 100.);
    }
    SECTION("joined up to near the tip") {
        // The hinge starts at 35 mm of 40 mm: below it lies the whole wing.
        for (double height : z) sections.push_back(cover_section(height, 35., 5.));
    }
    const AeroWing::ServoCover cover = AeroWing::plan_servo_cover(sections, z, AeroWing::AutoStiffenerParams());
    REQUIRE_FALSE(cover.found);
    REQUIRE(cover.layers.size() == z.size());
    for (const AeroWing::ServoCoverLayer &layer : cover.layers) {
        REQUIRE(layer.sites.empty());
        REQUIRE(layer.reserved.empty());
    }
}

TEST_CASE("AeroWing builds a sliced servo cover", "[AeroWing]")
{
    Model model;
    ModelObject *object = model.add_object();
    // The socket, the top of the cover and the hinged wing above it.
    object->add_volume(TriangleMesh(prism(cover_section(1.), 0., 5.)));
    object->add_volume(TriangleMesh(prism(cover_section(6.), 5., 7.)));
    object->add_volume(TriangleMesh(prism(cover_section(8.), 7., 20.)));
    object->add_instance();
    object->ensure_on_bed();
    DynamicPrintConfig config = test_config();
    config.set_key_value("spiral_mode", new ConfigOptionBool(true));
    config.set_key_value("aero_wing_mode", new ConfigOptionBool(true));
    config.set_key_value("aero_wing_servo_cover", new ConfigOptionBool(true));
    const AeroWingStiffenerLayout layout = GENERATE(awslManual, awslDiagonal);
    config.set_key_value("aero_wing_stiffener_layout", new ConfigOptionEnum<AeroWingStiffenerLayout>(layout));
    config.set_key_value("aero_wing_stiffener_spacing", new ConfigOptionFloat(4.));
    config.set_key_value("aero_wing_diagonal_stiffener_spacing", new ConfigOptionFloat(6.));
    config.set_key_value("wall_loops", new ConfigOptionInt(1));
    config.set_key_value("bottom_shell_layers", new ConfigOptionInt(2));
    config.set_key_value("bottom_shell_thickness", new ConfigOptionFloat(0.));
    config.set_key_value("top_shell_layers", new ConfigOptionInt(0));
    config.set_key_value("sparse_infill_density", new ConfigOptionPercent(0.));
    config.set_key_value("detect_overhang_wall", new ConfigOptionBool(false));
    config.set_key_value("detect_thin_wall", new ConfigOptionBool(false));
    config.set_key_value("enable_prime_tower", new ConfigOptionBool(false));
    config.set_key_value("brim_type", new ConfigOptionEnum<BrimType>(btNoBrim));
    config.set_key_value("skirt_loops", new ConfigOptionInt(0));
    Print print;
    print.set_status_silent();
    print.set_no_check_flag(true);
    print.auto_assign_extruders(object);
    print.apply(model, config);
    print.process();
    const PrintObject &print_object = *print.objects().front();
    std::string warnings;
    for (const auto &warning : print_object.step_state_with_warnings(posPerimeters).warnings) warnings += warning.message;
    REQUIRE(warnings == "");
    // Layer coordinates are centred on the object.
    const double offset = unscale<double>(print_object.center_offset().x());
    const double width  = print_object.layers().front()->regions().front()->flow(frExternalPerimeter).width();
    const double hinge = cover_hinge - offset, cut = hinge - cover_radius - 2.5 * width;
    size_t socket_layers = 0, roof_layers = 0, transition_layers = 0;
    for (const Layer *layer : print_object.layers()) {
        if (layer->id() < 2) continue;
        const auto perimeters = layer->regions().front()->perimeters.flatten();
        REQUIRE(perimeters.items_count() == 1);
        const auto *loop = dynamic_cast<const ExtrusionLoop *>(perimeters.entities.front());
        REQUIRE(loop != nullptr);
        check_closed(*loop);
        const double spacing = Flow::rounded_rectangle_extrusion_spacing(loop->paths.front().width, loop->paths.front().height);
        size_t behind = 0, hanging = 0;
        for (const ExtrusionPath *fin : fins_of(*loop)) {
            const double root = unscale<double>(fin->last_point().x());
            // The middle of the rounded tip of a hanging fin lies below its root.
            const bool down = fin->polyline.points[8].y() < fin->last_point().y();
            // Its outward lane runs one spacing before its root, or after it when hanging.
            const double lo = down ? root : root - spacing, hi = down ? root + spacing : root;
            // Nothing between the cut and the hinge in the cover and right above it.
            if (layer->slice_z < 7. + 2.5 * width)
                REQUIRE((hi < cut || lo > hinge));
            if (lo > hinge) ++behind;
            if (down) ++hanging;
        }
        if (layer->slice_z < 5.) {
            ++socket_layers;
            // Ties every five widths join the socket to both skins.
            REQUIRE(behind > 10);
            REQUIRE(hanging > 4);
        } else if (layer->slice_z < 7.) {
            ++roof_layers;
            REQUIRE(behind > 5);
            REQUIRE(hanging == 0);
        } else if (layer->slice_z < 12.) {
            ++transition_layers;
            // They continue into the control surface.
            REQUIRE(behind > 5);
        } else
            REQUIRE(layer->aero_wing_reserved.empty());
    }
    REQUIRE(socket_layers == 23);
    REQUIRE(roof_layers == 10);
    REQUIRE(transition_layers == 25);

    SECTION("a wing without a cover gets a warning") {
        model.objects.front()->clear_volumes();
        model.objects.front()->add_volume(TriangleMesh(prism(cover_section(8.), 0., 20.)));
        print.apply(model, config);
        print.process();
        const auto warnings = print.objects().front()->step_state_with_warnings(posPerimeters).warnings;
        REQUIRE(warnings.size() == 1);
        REQUIRE(warnings.front().message.find("found no servo cover") != std::string::npos);
        for (const Layer *layer : print.objects().front()->layers())
            REQUIRE(layer->aero_wing_reserved.empty());
    }
}


