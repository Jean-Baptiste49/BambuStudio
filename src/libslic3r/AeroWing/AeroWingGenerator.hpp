#ifndef slic3r_AeroWingGenerator_hpp_
#define slic3r_AeroWingGenerator_hpp_

#include "../ExPolygon.hpp"
#include "../ExtrusionEntity.hpp"

namespace Slic3r::AeroWing {

// All entry points accept a common XY orientation around Z, in [-180, 180]
// degrees: 0 points along +Y, +90 along -X, -90 along +X. Spacing, tilt,
// grid_origin_x and hole connections use this rotated frame, anchored at the
// object origin. The default preserves the original orientation.
struct StiffenerGrid {
    double spacing_mm;
    double angle_degrees;
};

// A stiffener at a fixed X of the rotated frame, e.g. from plan_stiffeners().
// Where two stiffeners would be too close, the higher priority is kept.
struct StiffenerSite {
    coord_t x        = 0;
    int     priority = 0;
    // A lightening hole crossing the stiffener on this layer, as Y of the rotated
    // frame: the stiffener then stops below hole_bottom, and a second one hangs
    // from the wall it points at down to hole_top. None unless hole_top > hole_bottom.
    coord_t hole_bottom = 0;
    coord_t hole_top    = 0;
    // Join the walls around a hole of the section, as in a servo cover: the
    // stiffener may be as short as a hole tie, and where it stops at a hole, a
    // second one hangs from the wall it points at down to that hole.
    bool    both_walls  = false;

    bool has_hole() const { return hole_top > hole_bottom; }
};

// Everything that places stiffeners on one layer.
struct StiffenerLayout {
    // Repeated grids, as in manual placement (priority 0).
    std::vector<StiffenerGrid> grids;
    // Explicit positions, as planned by automatic placement.
    std::vector<StiffenerSite> sites;
    // X ranges of the rotated frame kept for the servo cover (see plan_servo_cover()):
    // no other stiffener touches them, only its own and hole ties.
    std::vector<std::pair<coord_t, coord_t>> reserved;
    // Also join every hole to the wall below it, with a stiffener on its connector
    // axis, so a rod tunnel connects both skins. These outrank all other stiffeners.
    bool tie_holes = false;
    // End each stiffener one extrusion spacing from the wall it points at, so its
    // tip fuses with that wall as adjacent perimeters do. Otherwise the tip stops
    // one extrusion width short and only touches it.
    bool bond_tips = false;
};

// Insert one two-pass fin into an existing exterior loop. The attachment is at
// the lowest intersection with a +Y line offset from the XY bounding box centre.
// The preceding exterior segment is replaced by a direct connection to the fin.
// G-code export aligns the loop start/end with the preceding nozzle position.
// The remaining exterior segments retain their flow. Returns true if a fin was
// added, its shifted axis misses the section, or there is insufficient room.
// In both skipped cases the loop is unchanged. Returns false, without modifying
// the loop, for invalid inputs or unsupported geometry (e.g. holes or bridges).
// Angle is around Y, measured from +Z toward +X. Height is in mm above the
// first spiral layer; the attachment shifts by height * tan(angle) along X.
bool add_stiffener(ExtrusionLoop &loop, double angle_degrees = 0., double height_from_first_spiral_layer = 0.,
                   double orientation_degrees = 0.);

// Fill the section with parallel fins on a fixed X grid. Spacing is measured
// along X in mm; grid_origin_x uses scaled object coordinates and stays fixed
// across layers. Each layer shifts the grid by height * tan(angle).
// Fins without enough clearance are skipped. False leaves the entire loop
// unchanged; true may also leave it unchanged if no fin fits.
bool add_stiffeners(ExtrusionLoop &loop, double spacing_mm, double angle_degrees = 0.,
                    double height_from_first_spiral_layer = 0., coord_t grid_origin_x = 0,
                    double orientation_degrees = 0.);

// Combine grids in perimeter traversal order, sharing clearance checks so
// coincident or neighbouring fins are not extruded twice.
bool add_stiffeners(ExtrusionLoop &loop, const std::vector<StiffenerGrid> &grids,
                   double height_from_first_spiral_layer = 0., coord_t grid_origin_x = 0,
                   double orientation_degrees = 0.);

// As above for a whole layout. An empty layout is valid and adds nothing.
bool add_stiffeners(ExtrusionLoop &loop, const StiffenerLayout &layout,
                    double height_from_first_spiral_layer = 0., coord_t grid_origin_x = 0,
                    double orientation_degrees = 0.);

// Join every hole from the +Y side at its central X, chaining downward along
// -Y through preceding holes when needed, then add the
// regular grid where it fits in the material. Each hole is traversed once, with
// a short opening between distinct entry/exit ports to avoid backtracking.
// The two perimeter centrelines must be more than one extrusion width apart
// (their walls must not overlap); closer than two widths, the connector tapers
// straight into both contours.
// Hole contours may contain overhang perimeter segments; their roles and flows
// are preserved, including on connections originating from those segments.
// Holes too small for distinct entry/exit ports are omitted and treated as closed.
// Other failures leave the exterior intact.
bool connect_holes(ExtrusionLoop &outer, const std::vector<ExtrusionLoop> &holes,
                   double spacing_mm, double angle_degrees = 0.,
                   double height_from_first_spiral_layer = 0., coord_t grid_origin_x = 0,
                   double orientation_degrees = 0.);

bool connect_holes(ExtrusionLoop &outer, const std::vector<ExtrusionLoop> &holes,
                   const std::vector<StiffenerGrid> &grids,
                   double height_from_first_spiral_layer = 0., coord_t grid_origin_x = 0,
                   double orientation_degrees = 0.);

bool connect_holes(ExtrusionLoop &outer, const std::vector<ExtrusionLoop> &holes,
                   const StiffenerLayout &layout,
                   double height_from_first_spiral_layer = 0., coord_t grid_origin_x = 0,
                   double orientation_degrees = 0.);

// Stiffeners laid out by automatic placement in the main part of the object.
enum class StiffenerPattern {
    // Stiffeners along Z, following the shape.
    Spanwise,
    // Straight stiffeners crossing at plus and minus the diagonal angle, from
    // end to end of the part, e.g. from the leading edge to the hinge.
    Diagonal,
    // Both of the above.
    Triangular,
};

// Priorities of planned stiffeners. Hole ties outrank them all, grids come last (0).
constexpr int servo_cover_priority         = 4;
constexpr int main_stiffener_priority      = 3;
constexpr int spanwise_stiffener_priority  = 2;
constexpr int diagonal_stiffener_priority  = 1;

// Automatic placement parameters.
struct AutoStiffenerParams {
    // Distance between parallel spanwise stiffeners: they keep it where a section
    // is thickest and get further apart where it is thinner.
    double spacing_mm          = 20.;
    // Steepest printable stiffener tilt from vertical.
    double max_tilt_degrees    = 45.;
    // Outer wall line width.
    double line_width_mm       = 0.42;
    double orientation_degrees = 0.;
    StiffenerPattern pattern   = StiffenerPattern::Spanwise;
    // Tilt from vertical of diagonal stiffeners, at most max_tilt_degrees.
    double diagonal_angle_degrees = 45.;
    // Distance between parallel diagonal stiffeners, measured perpendicular to them.
    double diagonal_spacing_mm    = 20.;
    // Holes, such as carbon rod tunnels, are tied to both skins and stand in for
    // the spanwise stiffeners running within a quarter spacing of them.
    bool rod_holes = false;
    // Cut lightening holes into the diagonal stiffeners between their crossings.
    // Spanwise ones, including the main stiffener, stay solid.
    bool lightening_holes = false;
};

// Plan stiffeners for a whole object. sections[i] is the main cross-section of
// the i-th layer (scaled object coordinates), or empty when that layer gets no
// automatic stiffeners; z[i] is its slice height in mm, increasing with i.
// Each part of a section between necks thinner than two line widths (such as a
// living hinge) is stiffened on its own, sampled as the room for a fin at each X.
// Its main stiffener runs through the thickest station, smoothly kept a little
// inside the part (half a spacing in a control surface). The part with the
// thickest section also gets the pattern's other stiffeners; the others, such
// as an elevon, only spanwise ones. Spanwise stiffeners follow the main one at
// the spacing, measured along the section weighted by the square root of the
// local thickness: under bending, skin stress grows with thickness while the
// buckling stress of a panel falls with the square of its width. They stay a
// quarter spacing away from the ends of their part, where the walls meet.
// Diagonal ones are straight, the diagonal spacing apart, anchored where the
// main stiffener starts, and cross the part right up to its ends, such as the
// leading edge and the hinge. Every stiffener follows its station along Z,
// smoothed and limited to the maximum tilt, and ends where no fin fits along
// both of its passes, including under a hole of the section. Returns every
// layer's sites in the rotated frame.
std::vector<std::vector<StiffenerSite>> plan_stiffeners(const std::vector<ExPolygon> &sections,
                                                        const std::vector<double> &z,
                                                        const AutoStiffenerParams &params);

// The stiffeners of a servo cover on one layer, in the rotated frame.
struct ServoCoverLayer {
    std::vector<StiffenerSite>               sites;
    std::vector<std::pair<coord_t, coord_t>> reserved;
};

// Where the hinge was found, for reports and tests (mm, rotated frame).
struct ServoCover {
    bool   found     = false;
    size_t top_layer = 0;  // the lowest layer of the hinge, right above the cover
    double hinge_x   = 0.; // the hinge axis
    double hinge_y   = 0.;
    double radius    = 0.; // from the hinge axis to the cover's skins
    int    side      = 0;  // +1 when the control surface lies toward +X
    std::vector<ServoCoverLayer> layers;
};

// A control surface such as an elevon may still be joined to the wing below the
// layer where its hinge starts: there, at the root, it forms a servo cover that
// is cut free from the wing after printing and turns about the hinge with the
// control surface. The hinge is the lowest neck (see plan_stiffeners()) that
// splits a part off the main one above a section still joined across it. Below
// it, the cover gets stiffeners every few line widths behind the hinge, which
// join the walls of a socket inside it to both skins, and they continue a few
// millimetres into the control surface to carry the servo's force into it. In
// front of the hinge, a band one cover radius wide plus a margin is reserved
// without stiffeners in the cover and just above it, so the cover is held to
// the wing by its skin only. Not found, every layer is empty.
ServoCover plan_servo_cover(const std::vector<ExPolygon> &sections, const std::vector<double> &z,
                            const AutoStiffenerParams &params);

// A tapering section can pinch off a tiny fragment, e.g. the nose ahead of an
// elevon cutout near a wing tip. One spiral loop cannot visit it, and standard
// spiral vase mode discards it too. True if an island of `area` (scaled units,
// as ExPolygon::area()) is negligible next to the main section: at most 5% of
// its area and no larger than a square of four extrusion widths.
bool is_negligible_island(double area, double main_area, double extrusion_width_mm);

} // namespace Slic3r::AeroWing

#endif
