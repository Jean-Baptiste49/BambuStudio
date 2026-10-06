// TEMPORARY diagnostic harness (not part of the regression suite).
// Slices an STL with AeroWing settings and reports every failing layer.
#include <catch2/catch.hpp>

#include "libslic3r/AeroWing/AeroWingGenerator.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/SVG.hpp"

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>

using namespace Slic3r;

namespace {
// As in test_aero_wing.cpp: 17 points ending in a straight segment one line
// width long into the root, which a stretch of skin with 17 points lacks.
bool is_fin(const ExtrusionPath &path)
{
    const Points &points = path.polyline.points;
    if (points.size() != 17) return false;
    const double spacing = Flow::rounded_rectangle_extrusion_spacing(path.width, path.height);
    auto distance = [](const Point &a, const Point &b) { return unscale<double>((a - b).cast<double>().norm()); };
    return std::abs(distance(points[15], points[16]) - path.width) < 0.01 &&
           std::abs(distance(points[1], points[16]) - std::hypot(spacing, path.width)) < 0.01;
}

DynamicPrintConfig diag_config()
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    for (const std::string &key : config.keys()) {
        ConfigOption *option = config.option(key);
        if (auto *values = dynamic_cast<ConfigOptionEnumsGeneric *>(option))
            values->keys_map = print_config_def.get(key)->enum_keys_map;
        if (auto *values = dynamic_cast<ConfigOptionEnumsGenericNullable *>(option))
            values->keys_map = print_config_def.get(key)->enum_keys_map;
    }
    for (const char *env : {"AERO_WING_MACHINE", "AERO_WING_PROCESS", "AERO_WING_FILAMENT"}) {
        const char *path = std::getenv(env);
        if (path == nullptr) continue;
        DynamicPrintConfig loaded;
        std::map<std::string, std::string> key_values;
        std::string reason;
        ConfigSubstitutionContext substitutions(ForwardCompatibilitySubstitutionRule::Enable);
        REQUIRE(loaded.load_from_json(path, substitutions, true, key_values, reason) == 0);
        for (const std::string &key : loaded.keys())
            if (config.has(key)) config.set_key_value(key, loaded.option(key)->clone());
    }
    config.set_key_value("spiral_mode", new ConfigOptionBool(true));
    config.set_key_value("aero_wing_mode", new ConfigOptionBool(true));
    if (const char *s = std::getenv("AERO_WING_SET")) {
        // key=value;key=value
        std::stringstream ss(s);
        std::string item;
        while (std::getline(ss, item, ';')) {
            const size_t eq = item.find('=');
            if (eq == std::string::npos) continue;
            ConfigSubstitutionContext ctx(ForwardCompatibilitySubstitutionRule::Disable);
            config.set_deserialize(item.substr(0, eq), item.substr(eq + 1), ctx);
        }
    }
    return config;
}
}

TEST_CASE("AeroWing STL diagnostic", "[.diag]")
{
    const char *stl = std::getenv("AERO_WING_STL");
    REQUIRE(stl != nullptr);
    Model model = Model::read_from_file(stl);
    REQUIRE(model.objects.size() == 1);
    ModelObject *object = model.objects.front();
    const double rotate_x = std::getenv("AERO_WING_ROTATE_X") ? std::atof(std::getenv("AERO_WING_ROTATE_X")) : -90.;
    object->rotate(rotate_x * PI / 180., Axis::X);
    if (const char *rz = std::getenv("AERO_WING_ROTATE_Z")) object->rotate(std::atof(rz) * PI / 180., Axis::Z);
    object->center_around_origin();
    if (object->instances.empty()) object->add_instance();
    object->instances.front()->set_offset(Vec3d(128., 128., 0.));
    object->ensure_on_bed();
    DynamicPrintConfig config = diag_config();
    {
        const BoundingBoxf3 bb = object->instance_bounding_box(0);
        std::cout << "object bbox min " << bb.min.transpose() << " max " << bb.max.transpose()
                  << " layer_height " << config.opt_float("layer_height")
                  << " initial " << config.opt_float("initial_layer_print_height") << std::endl;
    }
    Print print;
    print.set_status_silent();
    print.set_no_check_flag(true);
    print.auto_assign_extruders(object);
    print.apply(model, config);
    std::string first_error;
    try {
        print.process();
    } catch (const std::exception &ex) {
        first_error = ex.what();
    }
    std::cout << "print.process(): " << (first_error.empty() ? std::string("OK") : "ERROR: " + first_error) << std::endl;
    REQUIRE(!print.objects().empty());
    PrintObject *po = print.objects_mutable().front();
    for (const auto &warning : po->step_state_with_warnings(posPerimeters).warnings)
        std::cout << "perimeter warning: " << warning.message << std::endl;
    if (first_error.empty()) {
        // State left by the full pipeline, before the per-layer re-run below.
        const int bottom_layers = config.opt_int("bottom_shell_layers");
        size_t spiral_layers_with_fills = 0;
        for (const Layer *layer : po->layers()) {
            size_t dropped = 0, fills = 0;
            for (const LayerRegion *region : layer->regions()) {
                dropped += region->aero_wing_dropped_islands;
                fills += region->fills.items_count();
            }
            if (int(layer->id()) >= bottom_layers && fills > 0) ++spiral_layers_with_fills;
            if (dropped > 0)
                std::cout << "dropped " << dropped << " fragment(s) at layer " << layer->id() << " z=" << layer->print_z
                          << " fills=" << fills << std::endl;
        }
        std::cout << "spiral layers with fills: " << spiral_layers_with_fills << std::endl;
        {
            // Servo cover: the layers with reserved ranges, and where they start.
            size_t reserved_layers = 0;
            for (const Layer *layer : po->layers()) {
                if (layer->aero_wing_reserved.empty()) continue;
                if (reserved_layers++ == 0 || layer->upper_layer == nullptr || layer->upper_layer->aero_wing_reserved.empty() ||
                    layer->upper_layer->aero_wing_reserved.front() != layer->aero_wing_reserved.front())
                    std::cout << "servo cover: layer " << layer->id() << " z=" << layer->print_z << " reserved from x="
                              << unscale<double>(layer->aero_wing_reserved.front().first) << " to "
                              << unscale<double>(layer->aero_wing_reserved.front().second) << std::endl;
            }
            std::cout << "servo cover: " << reserved_layers << " layers with reserved ranges" << std::endl;
        }

        // Raw sections (object coordinates, mm) and every extruded loop path, for
        // prototyping the planner outside the slicer.
        if (const char *path = std::getenv("AERO_WING_SECTIONS")) {
            std::ofstream out(path);
            auto write = [&out](char tag, const Points &points) {
                out << tag << ' ' << points.size();
                for (const Point &p : points) out << ' ' << unscale<double>(p.x()) << ' ' << unscale<double>(p.y());
                out << '\n';
            };
            for (const Layer *layer : po->layers()) {
                out << "L " << layer->id() << ' ' << layer->slice_z << ' ' << layer->print_z << ' ' << layer->lslices.size() << '\n';
                for (const ExPolygon &expolygon : layer->lslices) {
                    write('C', expolygon.contour.points);
                    for (const Polygon &hole : expolygon.holes) write('H', hole.points);
                }
                for (const ExtrusionEntity *entity : layer->regions().front()->perimeters.flatten().entities)
                    if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity))
                        for (const ExtrusionPath &p : loop->paths) write('P', p.polyline.points);
            }
        }

        // Automatic placement: planned sites against the fins actually built by
        // the full pipeline, plus a CSV of every fin for plotting.
        std::ofstream csv;
        if (const char *path = std::getenv("AERO_WING_FIN_CSV")) {
            csv.open(path);
            csv << "layer,z,root_x,root_y,tip_y,length,priority,hanging\n";
        }
        size_t planned = 0, built = 0, missing = 0, fin_count = 0, holes_planned = 0, holes_built = 0;
        double fin_length = 0., max_main_step = 0.;
        std::vector<coord_t> built_below;
        std::map<int, size_t> missing_by_priority;
        for (const Layer *layer : po->layers()) {
            const auto flat = layer->regions().front()->perimeters.flatten();
            std::vector<const ExtrusionPath *> fins;
            for (const ExtrusionEntity *entity : flat.entities)
                if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity))
                    for (const ExtrusionPath &path : loop->paths)
                        if (is_fin(path)) fins.push_back(&path);
            fin_count += fins.size();
            planned += layer->aero_wing_sites.size();
            std::vector<coord_t> built_here;
            for (const AeroWing::StiffenerSite &site : layer->aero_wing_sites) {
                const bool found = std::any_of(fins.begin(), fins.end(), [&site](const ExtrusionPath *fin) { return fin->last_point().x() == site.x; });
                if (found) {
                    ++built;
                    if (site.has_hole()) {
                        // The generator prints the layer solid where a stub would be too short.
                        ++holes_planned;
                        const double gap = scale_(Flow::rounded_rectangle_extrusion_spacing(fins.front()->width, fins.front()->height));
                        if (std::any_of(fins.begin(), fins.end(), [&](const ExtrusionPath *fin) {
                                return std::abs(double(fin->last_point().x()) - (double(site.x) - gap)) <= 1.; }))
                            ++holes_built;
                        else
                            std::cout << "  hole printed solid: layer " << layer->id() << " z=" << layer->print_z
                                      << " x=" << unscale<double>(site.x) << " priority " << site.priority << std::endl;
                    }
                    built_here.push_back(site.x);
                    // The same stiffener on the layer below is the closest one within 3 mm.
                    double step = 3.;
                    for (coord_t below : built_below) step = std::min(step, std::abs(unscale<double>(site.x - below)));
                    if (step < 3.) max_main_step = std::max(max_main_step, step);
                } else {
                    ++missing;
                    ++missing_by_priority[site.priority];
                    std::cout << "  not built: layer " << layer->id() << " z=" << layer->print_z << " x=" << unscale<double>(site.x)
                              << " priority " << site.priority << std::endl;
                }
            }
            built_below = std::move(built_here);
            for (const ExtrusionPath *fin : fins) {
                // A stub hanging across a lightening hole points down from its root.
                coord_t top = fin->last_point().y(), bottom = top;
                for (const Point &point : fin->polyline.points) {
                    top    = std::max(top, point.y());
                    bottom = std::min(bottom, point.y());
                }
                const bool   hanging = top - fin->last_point().y() < fin->last_point().y() - bottom;
                const coord_t tip    = hanging ? bottom : top;
                const double length = unscale<double>(std::abs(tip - fin->last_point().y()));
                fin_length += length;
                const double spacing = scale_(Flow::rounded_rectangle_extrusion_spacing(fin->width, fin->height));
                int priority = -1;
                for (const AeroWing::StiffenerSite &site : layer->aero_wing_sites)
                    if (hanging ? std::abs(double(fin->last_point().x()) - (double(site.x) - spacing)) <= 1.
                                : site.x == fin->last_point().x())
                        priority = site.priority;
                if (csv.is_open())
                    csv << layer->id() << ',' << layer->print_z << ',' << unscale<double>(fin->last_point().x()) << ','
                        << unscale<double>(fin->last_point().y()) << ',' << unscale<double>(tip) << ',' << length << ','
                        << priority << ',' << int(hanging) << '\n';
            }
        }
        std::cout << "fins built: " << fin_count << ", total fin length " << fin_length << " mm"
                  << " (x2 lanes x layer height = web volume " << 2. * fin_length * config.opt_float("layer_height") * 0.42 << " mm3)" << std::endl;
        std::cout << "automatic sites planned: " << planned << ", built: " << built << ", not built: " << missing;
        for (const auto &[priority, count] : missing_by_priority) std::cout << " [priority " << priority << ": " << count << "]";
        std::cout << ", largest step of a stiffener between layers: " << max_main_step << " mm" << std::endl;
        std::cout << "lightening holes: planned on " << holes_planned << " built stiffener layers, built " << holes_built
                  << ", printed solid " << holes_planned - holes_built << std::endl;

        // The real exporter: filament weight, and every spiral layer one
        // continuous extrusion (no travel or retraction between its moves).
        if (const char *path = std::getenv("AERO_WING_GCODE")) {
            GCodeProcessorResult result;
            print.export_gcode(path, &result, nullptr);
            std::ifstream file(path);
            const std::string exported((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
            GCodeReader reader;
            reader.apply_config(config);
            const std::string layer_tag = ";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Layer_Change);
            const int layers = int(po->layers().size());
            int layer_id = -1;
            std::map<int, size_t> broken;
            reader.parse_buffer(exported, [&](GCodeReader &r, const GCodeReader::GCodeLine &line) {
                if (line.raw() == layer_tag) ++layer_id;
                // Skip the first spiral layer and the closed top.
                if (layer_id <= config.opt_int("bottom_shell_layers") || layer_id + 3 >= layers) return;
                if ((line.cmd_is("G0") || line.cmd_is("G1")) &&
                    (line.retracting(r) || (line.dist_XY(r) > 0. && !line.extruding(r))))
                    ++broken[layer_id];
            });
            for (size_t pos = exported.find("; total filament weight"); pos != std::string::npos; pos = std::string::npos)
                std::cout << exported.substr(pos, exported.find('\n', pos) - pos) << std::endl;
            std::cout << "spiral layers with a travel or retraction: " << broken.size();
            for (const auto &[id, count] : broken) std::cout << " " << id << "(" << count << ")";
            std::cout << std::endl;
        }
    }
    std::set<int> svg_layers;
    if (const char *s = std::getenv("AERO_WING_SVG_LAYERS")) {
        std::stringstream ss(s);
        std::string item;
        while (std::getline(ss, item, ',')) svg_layers.insert(std::atoi(item.c_str()));
    }
    size_t failures = 0, aero_layers = 0, total_fins = 0, overhang_layers = 0;
    std::map<std::string, std::vector<std::pair<int, double>>> by_message;
    for (Layer *layer : po->layers()) {
        std::string message;
        try {
            layer->make_perimeters();
        } catch (const std::exception &ex) {
            message = ex.what();
        }
        const LayerRegion *region = layer->regions().front();
        if (!message.empty()) {
            ++failures;
            by_message[message].push_back({int(layer->id()), layer->print_z});
            continue;
        }
        const auto flat = region->perimeters.flatten();
        size_t fins = 0;
        bool aero = false, overhang = false;
        for (const ExtrusionEntity *entity : flat.entities)
            if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity)) {
                aero |= bool(loop->loop_role() & elrAeroWing);
                for (const ExtrusionPath &path : loop->paths) {
                    if (is_fin(path)) ++fins;
                    overhang |= path.role() == erOverhangPerimeter;
                }
            }
        aero_layers += aero;
        total_fins += fins;
        overhang_layers += overhang;
        if (svg_layers.count(int(layer->id()))) {
            BoundingBox bbox = get_extents(region->slices.surfaces.front().expolygon);
            bbox.offset(scale_(1.));
            SVG svg((std::string("aero_layer_") + std::to_string(layer->id()) + ".svg").c_str(), bbox);
            for (const Surface &s : region->slices.surfaces) svg.draw(s.expolygon, "lightgray");
            for (const ExtrusionEntity *entity : flat.entities)
                if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity))
                    for (const ExtrusionPath &path : loop->paths)
                        svg.draw(path.polyline, is_fin(path) ? "red" : (path.role() == erOverhangPerimeter ? "orange" : "blue"), scale_(0.05));
            svg.Close();
        }
        if (std::getenv("AERO_WING_VERBOSE"))
            std::cout << "layer " << layer->id() << " z=" << layer->print_z << " surfaces=" << region->slices.surfaces.size()
                      << " holes=" << (region->slices.surfaces.empty() ? 0 : region->slices.surfaces.front().expolygon.holes.size())
                      << " loops=" << flat.entities.size() << " aero=" << aero << " fins=" << fins << " overhang=" << overhang << std::endl;
    }
    std::cout << "layers=" << po->layers().size() << " failures=" << failures << " aero_layers=" << aero_layers
              << " total_fins=" << total_fins << " layers_with_overhang_paths=" << overhang_layers << std::endl;
    for (const auto &[message, layers] : by_message) {
        std::cout << "  [" << layers.size() << " layers] " << message << "\n    layers:";
        size_t shown = 0;
        for (const auto &[id, z] : layers) {
            if (++shown > 12) { std::cout << " ..."; break; }
            std::cout << " " << id << "(z=" << z << ")";
        }
        std::cout << "\n    last: " << layers.back().first << "(z=" << layers.back().second << ")" << std::endl;
    }
}
