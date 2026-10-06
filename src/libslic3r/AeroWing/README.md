# AeroWing: parallel stiffeners

Enable **Others > AeroWing > Enable AeroWing mode** and **Special mode > Spiral
vase**. Start with an upright prism (for example a 30 × 20 × 20 mm box),
one material, one instance and a few solid bottom layers. Rebuild with
`cmake --build build --target BambuStudio -j 3` after changing the code
(see [Rebuilding](#rebuilding)).

**Stiffener layout** chooses how the stiffeners are placed: a **Manual grid**
(the default, described first) or one of the automatic layouts, **Spanwise**,
**Diagonal grid** and **Triangular grid** (see [Automatic stiffener
placement](#automatic-stiffener-placement)). The settings page only shows the
options of the chosen layout, and none but **Enable AeroWing mode** while
AeroWing is off.

| Option | Manual grid | Automatic layouts |
| --- | :---: | :---: |
| Stiffener spacing | ✓ | ✓ (spanwise stiffeners) |
| Stiffener angle, second set of stiffeners | ✓ | |
| Diagonal stiffener spacing and angle, lightening holes | | diagonal, triangular |
| Maximum stiffener tilt | | ✓ |
| Rod holes, servo cover, bonding, orientation, close top | ✓ | ✓ |

**Stiffener orientation** (−180° to +180°) rotates the whole AeroWing frame
about Z around the object origin: 0° keeps fins and hole connectors along +Y,
+90° points them along −X and −90° along +X. Spacing and both tilt angles are
then measured in that rotated frame, and the rules below apply to its rotated
X and Y axes.

**Stiffener spacing** sets the distance along X between successive stiffeners
in millimetres. A fixed grid centred on the object's X origin covers the entire
section on every spiral layer. For example, a 100 mm wide section with 20 mm
spacing has five candidate stiffeners, subject to clearance at each attachment.
At the lowest intersection of each grid line with the original exterior path,
the generator inserts an inward fin along +Y. Each connection omits the return
to its attachment point and all trailing exterior vertices closer than the
normal extrusion spacing. Existing fins are protected from this trimming.
The entry is interpolated on the actual contour segment at that distance from
the attachment. The preserved skin follows that segment up to the entry, so a
small concave detail does not turn the connection into an exterior chord when
the positions of polygon vertices change between layers.
Fins are inserted in perimeter traversal order for either winding direction.
**Stiffener angle** (enabled only in AeroWing mode) ranges from -89° to +89°:
it tilts the longitudinal stiffener around Y, with 0° vertical along Z.
Positive angles shift higher layers toward +X and negative angles toward -X.
The grid offset is `(slice_z - first_spiral_slice_z) * tan(angle)`, measured from
the first layer after the solid-bottom layer count and thickness requirements.
Thus all stiffeners are parallel, and the grid remains fixed relative to the
object even if individual section bounds change. New grid lines can enter the
section at upper layers when other lines leave it; coverage is not limited to
the stiffeners intersecting the first layer.
Within each XY layer, the fin still points along +Y. Its length is the distance
to the next boundary along +Y at the shifted X position minus one
extrusion width. If the shifted axis no longer crosses the section, the layer
keeps its ordinary perimeter without a fin or slicing error. The same applies
when the section is too short or narrow, or the fin or its connection would
leave the contour: that fin is skipped. Fins too close to an existing fin are
also skipped. If none fit, the original perimeter is preserved. Changing the
angle or spacing regenerates the perimeters. Each fin has two adjacent passes
at the normal extrusion spacing, a tapered attachment and a rounded tip. For an
object extruded along Z, successive fins form a longitudinal stiffener.

**Enable a second set of stiffeners** (manual grid only) adds another grid, with independent
**Second set stiffener spacing** and **Second set stiffener angle** controls.
These controls are enabled when both AeroWing and the second set are enabled.
The second set is off by default; its initial spacing is 20 mm and its angle is
-45°. Both sets use the same object X origin and first spiral layer as their
reference, with spacing along X and tilt around Y. Their candidate fins are
combined in perimeter traversal order into the same continuous loop. Coincident
fins are printed once; where fins from either set are too close, only the first
one in traversal order is kept. Both sets use the same hole and connector
clearance rules. Changing either set regenerates the perimeters.

**Bond stiffeners to the opposite wall** (on by default) ends each fin one
extrusion spacing from the wall it points at, instead of one full line width.
The rounded tip then overlaps that wall exactly like two adjacent perimeters
(0.04 mm at 0.42 mm lines and 0.2 mm layers) and fuses with it, so the fin
joins both skins: it carries shear between them and supports the far skin
against buckling, instead of only touching it. The gap is measured from every
point of the rounded tip to the nearest wall, so a sloping or curved skin, or
a hole, gets the same overlap as a flat one. Disable it to get the previous
touching tips.

The exterior and all fins are paths within **one closed ExtrusionLoop**. Bottom
layers use normal slicing. No STL/3MF mesh is edited. Disabling AeroWing
invalidates slicing and restores standard vase behavior.

**Close top layer** caps the final two layers with solid infill using the top
surface settings. Both layers print without spiral motion or stiffeners, and
holes in the model remain open. The cap layer count is fixed at two; no extra
configuration is needed. Existing solid bottom layers are preserved on short
objects.

## Automatic stiffener placement

The automatic layouts of **Stiffener layout** replace the manual grid with
stiffeners planned from the whole object before its walls are generated. They
are intended for wings printed upright: the section is the airfoil, and the fins, along the
rotated Y axis, cross its thickness. Seen from above the wing, each stiffener is
a line along the span, and its tilt is how fast that line moves along the chord.

1. Every spiral layer's main section is sampled along X, a quarter line width
   apart and just beside every contour vertex. At each sample, the room for a
   fin is the distance from the lowest wall to the next wall above it.
2. Where that room is thinner than two line widths, the section is split into
   separate parts: a living hinge in front of an elevon, for example, or the
   pinched leading and trailing edges. Each part is followed up through the
   layers by its largest overlap and is stiffened on its own. The part with the
   thickest section is the main part (the wing in front of the elevon); every
   other part, such as the elevon, only gets spanwise stiffeners.
3. The main stiffener (priority 3) runs along the thickest station of each
   part, the centre of the region within 2% of its greatest thickness. There a
   fin adds the most bending stiffness and shear area for its weight. It stays
   a quarter spacing inside the main part (at most a quarter of the part), and
   half a spacing inside other parts, where the thickest station is right
   behind the hinge; a part shorter than one spacing gets it in the middle.
   These bounds are soft: they round the corner off over a tenth of the
   spacing, so the stiffener turns gently where the thickest station comes
   close to them, as it does in front of the hinge near a swept tip.
4. **Stiffener layout** chooses the rest of the main part's stiffeners:
   - *Spanwise*: stiffeners (priority 2) laid off from the main one at
     **Stiffener spacing**, measured along the section weighted by the square
     root of the local thickness. Under bending, the skin stress grows with the
     distance from the neutral axis, while a skin panel's buckling stress falls
     with the square of its width, so panels may widen where the section is
     thinner. In this weighted measure, panels between stiffeners are exactly
     one spacing wide, and those at the ends of a part at most 1.25 spacings.
   - *Diagonal grid*: straight stiffeners (priority 1) at plus and minus
     **Diagonal stiffener angle** (45° by default, at most **Maximum
     stiffener tilt**), with parallel ones **Diagonal stiffener spacing**
     apart measured perpendicular to them, so they form diamonds with sides of
     one diagonal spacing at 45°. Both families start at the root of the main stiffener and cross the
     whole main part: each line runs right up to the leading edge and the
     hinge, and ends where a fin no longer fits along both of its passes
     (five line widths of room). Unlike spanwise stiffeners, they tie the
     skins together along the chord as well, so they keep the airfoil in shape
     against twisting and shear, for about 1.9 times the material at the same
     spacing.
   - *Triangular grid*: both of the above.

   Other parts, such as an elevon, get the spanwise layout whatever the
   layout, at **Stiffener spacing**: on OnePieceWingTipLeft_v6, that is one
   stiffener along the elevon.
   Spanwise stiffeners keep a quarter spacing from the ends of their part,
   where the walls meet anyway; only diagonal ones run right up to them.
5. Each spanwise stiffener then follows its station from layer to layer.
   Stations that jump for less than 8 mm of height, such as at a root rib, are
   replaced by the local median; steady trends are kept. The shift between
   successive layers is limited to the layer height times the tangent of
   **Maximum stiffener tilt** (45° by default, so each layer is supported by
   the one below); where the shape changes faster, near a swept tip for
   instance, a stiffener starts turning earlier and lags behind. Its turns are
   then rounded with a Gaussian of 3 mm along Z, which keeps its ends and
   steady trends in place and respects the tilt limit. Diagonal stiffeners are
   straight already.
6. A stiffener ends where no fin fits, that is where the section, or a hole
   of the section above the fin, leaves less than five line widths of room
   along either pass of the fin, and stretches shorter than 5 mm are dropped.
   So there are fewer stiffeners where the wing gets smaller: spanwise ones
   end as the leading edge sweeps past them, and diagonal ones as they run
   into the leading edge or the hinge.

Where two stiffeners would be too close on a layer, the one with the higher
priority is kept, or the first in traversal order between equals, such as two
diagonals where they cross; a stiffener that cannot be built releases its
neighbours. **Stiffener angle** and the second set of stiffeners belong to
the manual grid and are not used. The first spiral layer, orientation and hole
rules are those of the grid. The log reports how
many automatic stiffener sections were planned.

Before this layout, the main stiffener was kept a hard half spacing inside
its part. Near the tip of OnePieceWingTipLeft_v6, the thickest station moves
toward the hinge, so the stiffener stood still at x = 14 mm (object frame) for
4 mm of height and then moved on again: the step at z = 187-191 mm. It now
turns smoothly up to 2 mm below the tip.

### Rod holes as stiffeners

**Use rod holes as stiffeners** (on by default, grid and automatic placement)
treats every hole through the section, such as a tunnel for a carbon rod, as
a stiffener. Besides its connector to the wall above it (see [Holes](#holes)),
each hole is tied to the wall below it by a fin on its connector axis, which
outranks all other stiffeners, so the tunnel joins both skins. As a tie only
bridges the gap between two walls, it may be shorter than an ordinary fin: two
line widths instead of three. With automatic placement, a rod stands in for the
spanwise stiffeners (main and spanwise, not diagonal ones) that would run
within a quarter spacing of it, wherever it is tied to the skin below; the
planner takes a tie to fit where the hole is at least four line widths above
that skin (`tie_gap_widths`). Above the rod, or where it gets too close to the
skin for a tie, they continue on their own.

On OnePieceWingTipLeft_v6, the 5.3 mm tunnel runs up to z = 100 mm, but its
tie only fits up to z = 57 mm, where the material under the tunnel falls below
1.64 mm (`min_tie_widths`). The main stiffener, which starts next to the rod at
the root, is replaced by the rod up to z = 47 mm and then continues along the
thickest station to the tip; both overlap slightly where the tie ends.

### Lightening holes

**Lightening holes in diagonal stiffeners** (diagonal and triangular grids)
cuts a hole into the diagonal stiffeners between each two crossings to save
weight. Spanwise stiffeners, including the main one, always stay solid. On a
layer crossing a hole, the fin rising from the wall below stops at the bottom
of the hole, and a second fin hangs from the wall above down to its top, along
the same two passes: the loop visits the upper skin anyway. Both have free
rounded tips.

- A stiffener stays solid within five line widths (`hole_node_widths`) of
  another stiffener or of a hole in the section, and for one more line width
  along Z around such a node and at its ends, so its crossings and ends are
  intact.
- Each hole is centred across the stiffener and shaped like an egg: an
  ellipse along the free stretch, two line widths across at both ends, where
  the stub tips would fuse anyway, and as wide as the flanges allow in its
  middle. Each stub keeps a flange of 3.25 line widths, a quarter width more
  than the shortest stub that is built, or a tenth of the web height where
  that is more, so the stubs are only that short where the hole is widest.
  Holes smaller than three line widths across, or shorter than seven along Z,
  are not cut: they need a section about 4.8 mm thick at 0.42 mm lines.
- The bottom of a hole stays round: there the stubs only get shorter, which
  needs no support. Toward its top, each stub grows by at most one layer
  height per layer, also where the web narrows or moves, so the egg closes to
  a point at 45°, every layer of a stub is supported by the one below, and the
  full fin above spans at most a line width and a layer height on either side.
- Holes are at most one diagonal spacing long; posts of five line widths split
  longer free stretches. Between crossings, which are one diagonal spacing
  apart at 45°, there is one hole.
- If either stub would be shorter than three line widths on a layer, the layer
  is printed as a full fin.

On the diagonal grid of OnePieceWingTipLeft_v6, the holes become eggs up to
11 mm long along Z (16 mm along the stiffener) and 7 mm across near the root,
where the hexagons cut before were up to 10 mm long and 6 mm across. They now
reach sections 4.8 mm thick instead of 5.3 mm, and every planned hole is
built.

### Material on OnePieceWingTipLeft_v6

Stiffener material (two passes of 0.42 mm lines, 0.2 mm layers), estimated from
the built fins, including rod ties, at 20 mm spacing:

| Layout | Fins (layers of a stiffener) | Material |
| --- | ---: | ---: |
| Previous automatic layout | 3843 | 3656 mm³ |
| Spanwise | 3585 | 3316 mm³ |
| Diagonal grid | 6304 | 6165 mm³ |
| Diagonal grid, lightening holes | 6304 + 2691 hanging stubs | 4721 mm³ |
| Diagonal grid, both spacings 30 mm, lightening holes | 4839 + 1948 hanging stubs | 3409 mm³ |
| Triangular grid, lightening holes | 7676 + 2123 hanging stubs | 6740 mm³ |
| Triangular grid, diagonals 30 mm apart, lightening holes | 6287 + 1637 hanging stubs | 5400 mm³ |

Lightening holes save about 23% of the diagonal grid, whose stiffeners cross
every 14 mm. The earlier hexagonal holes saved 19% (5009 mm³), part of it in
the main stiffener, and 30% of the spanwise layout (2341 mm³) and some of the
triangular grid (6604 mm³), whose spanwise stiffeners now stay solid. A larger
diagonal spacing makes the grid lighter: the material scales with one over the
spacing. Running the diagonals up to the leading edge and the hinge added about
10% to the diagonal grid (5598 mm³ when they kept a quarter spacing from both).

Whole wing as exported by the CLI (user presets, PLA, rod holes used as
stiffeners): 20 mm manual grid 16.76 g; automatic spanwise 15.99 g; diagonal
grid 17.82 g, with holes 16.85 g (17.04 g with the hexagons); diagonal grid
with both spacings at 30 mm and holes 16.02 g; triangular grid with holes
18.16 g, with the diagonals 30 mm apart 17.30 g. All print in about 2 h 15 min,
and every spiral layer stays one continuous extrusion.

### Servo cover

**Servo cover** (off by default, every layout) handles a control surface that
is still joined to the wing below the layer where its hinge starts, such as the
root of the elevon on OnePieceWingTipLeft_v6. There, the root of the elevon is
a cover around the socket of the servo horn. Its nose is a cylinder about the
hinge axis, so that it can turn with the elevon once it has been cut free from
the wing after printing. A single spiral wall cannot print it as a separate
piece, so the cover stays joined to the wing on the print. AeroWing then keeps
that joint easy to cut and makes the cover itself sturdy:

1. **Finding the cover.** The hinge is the lowest neck (see step 2 of the
   automatic placement) that splits a part off the main one, right above a
   section still joined across it. The layers below form the cover, which must
   be shorter along Z than the control surface above it. A piece pinched off
   near a tip, with the whole wing below it, is not a cover. The hinge axis lies
   at the thinnest point of the neck, and the cover's radius reaches from there
   to its farthest skin. If no cover is found, slicing shows a warning and the
   option has no effect.
2. **The cut in front of the cover and above it.** From one radius plus 2.5
   line widths in front of the hinge, up to the hinge, no stiffener or grid fin
   is placed in the cover (`servo_cover_cut_margin_widths`). The same
   applies to the wing in front of the hinge for the first 2.5 line widths
   above the cover. There, the cover is held to the wing by its skin only, a
   single wall that a knife cuts easily.
3. **Reinforcing the cover.** Behind the hinge, from a line width beyond the
   hinge axis, the cover gets a stiffener every five line widths
   (`servo_cover_pitch_widths`; 2.1 mm at 0.42 mm lines: two passes and a gap
   of three widths). Each one joins whatever walls it meets. It may be as
   short as a hole tie, and where it stops at the socket, a second one hangs
   from the far skin down to the socket, along the same two passes. The socket
   is then tied to both skins every 2.1 mm, and above it they span the whole
   cover.
4. **Joining the control surface.** The cover's stiffeners continue 5 mm
   (`servo_cover_transition_mm`) into the control surface. Where the cover
   bulges out, the first layer of the control surface lies inside the cover's
   walls, over its hollow inside. That layer now rests on the cover's
   stiffeners, which carry on into the control surface along the same
   lines.

The ranges kept for the cover replace every other stiffener there: automatic
ones, a manual grid and the second set. Hole ties stay, and so does the
socket's connector, which the loop needs.

On OnePieceWingTipLeft_v6 (object frame), the hinge starts at z = 7.2 mm, with
its axis at x = 24.6 mm, y = −3.1 mm. The cover's nose has a radius of 5.7 mm
and meets the wing's skins at x ≈ 19.7 (lower) and 20.4 mm (upper). The band
without stiffeners runs from x = 17.9 mm to the hinge up to z = 8.2 mm. The
socket (x = 20.9 to 41.1 mm, up to z = 5.6 mm) is tied to both skins every
2.1 mm from x = 25.5 mm, beside its own connector and tie at x = 31 mm. Above
it, the stiffeners span the cover, and they continue into the elevon up to
z = 12 mm. Without this option, only that connector and tie held the socket,
nothing spanned the cover above it, and the first layer of the elevon, up to
2.5 mm inside the cover's walls, was printed over its hollow inside.

With the project's diagonal grid and ABS, the cover adds 0.25 g (15.47 to
15.72 g) and 2 minutes as sliced by the CLI. Every spiral layer stays one
continuous extrusion. The first layer, printed with wider 0.5 mm lines, has no
room for ties under the socket, with or without this option.

Automatic placement takes the outer wall line width from the spiral layers. Before
the servo cover, a project without solid bottom layers, such as this one, took
it from the first layer instead, whose initial layer line width (0.5 mm) then
scaled every limit in line widths. With 0.42 mm, the diagonal grid's lightening
holes are a little larger and more of them fit (on 1690 stiffener layers instead
of 1488): the test harness weighs the wing 0.43 g lighter (20.98 g instead of
21.41 g). The manual grid does not change.

## Holes

A connected section with N holes normally produces one exterior perimeter and
N hole perimeters. AeroWing joins them into a single extrusion loop. For each
hole, its bounding box centre X defines a connector along Y: depart from
the +Y side of the exterior toward -Y, follow the hole perimeter, and return
on an adjacent pass. Each hole is followed once, except for a short opening
between the connector's entry and exit; its separate extrusion entity is removed.
Original perimeter flow values are preserved. With **Use rod holes as
stiffeners** (on by default), each hole is also tied to the wall below it, see
[Rod holes as stiffeners](#rod-holes-as-stiffeners).
The exterior is traversed counter-clockwise and holes clockwise. For an arrival
from +Y, the outgoing lane is on the +X side and the return follows the central
axis. Each attachment uses two distinct points separated by the normal extrusion
spacing. All intervening contour vertices are removed, with the cut interpolated
on the boundary segment, just as for ordinary fins. The connection replaces
that short contour portion on both the parent boundary and the hole, avoiding
backtracking and crossings at the junction. The
lane order is never swapped to fit a narrow passage, and connectors that would
intersect an existing connector are rejected.

When another hole blocks the route toward -Y, the connector starts at the lower
boundary of the preceding hole above it. Successive holes are therefore visited on the same connected
branch, with the return pass leading back to the exterior. All connectors are
checked against the material between the contours, so none cross a hole interior.
Their positions follow the hole centres on each layer independently of the angle
and spacing of the ordinary grid. A grid fin meeting a hole is shortened to the
first hole boundary, keeping its rounded return tip and the usual one-extrusion-
width clearance to the perimeter centreline. The limit accounts for both passes,
including sloping hole boundaries and holes touching only the offset pass.
Grid fins that conflict with a dedicated connector or have insufficient room
even after shortening are omitted.

**Clearance between a hole and the skin.** Along the connector, the centrelines
of the hole wall and the wall above it must be more than one outer-wall line
width apart, so the two walls never overlap. Measured on the model, the material
between the hole and the surface must be thicker than two line widths (0.84 mm
at 0.42 mm; it used to be three, 1.26 mm). When the centrelines are less than two
widths apart, for example a carbon rod about 1 mm below a thin wing skin, the
outward lane tapers straight from the skin into the hole's port, meeting
halfway. A hole closer than that stops slicing with an error naming the layer's
Z. The limit is `min_connector_widths` in `AeroWingGenerator.cpp`. Below one
line width of material, the perimeter generator merges the two walls itself,
which is also reported as an error.

Every hole must be connected. Insufficient clearance for a hole connector causes
an explicit slicing error, leaving the original geometry intact. It does not
silently discard that hole's perimeter. The current route follows -Y from an upper
boundary; it does not detour around an obstruction in X. Separate disconnected
islands remain unsupported, except for negligible fragments (see below). On
solid-bottom layers the ordinary hole perimeters are printed normally, before
the continuous spiral traversal begins.

**Tiny fragments.** Near a tip, a tapering section can pinch off a tiny piece,
for example the nose ahead of an elevon cutout. A single spiral wall cannot reach
it, so AeroWing omits it, as standard spiral vase mode does, and shows one
warning listing the affected Z range. This applies to separate islands and to
pieces split off by a neck narrower than one line width. A piece is negligible
when its area is at most 5% of the main section and at most a square of four
line widths (about 2.8 mm² at 0.42 mm). Anything larger is still an error.

Placement follows the slicer's object coordinates; there is no airfoil or chord
recognition. Spacing is measured along X, not perpendicular to the inclined
stiffener planes.

Unsupported sections (significant extra islands, merged hole walls, thin-wall or
gap-fill extrusions, or overhang segments in the outer wall) produce a slicing
error rather than silently omitting the fin. Each AeroWing error names the Z
height of a failing layer (layers are sliced in parallel, so not necessarily the
lowest one). Overhang segments are only
supported on hole walls; for the outer wall, disable **Detect overhang wall**.
AeroWing preserves ordinary slicing contours so it can connect holes and detect
islands that standard vase slicing would otherwise discard/fill.

Nearest-point seam relocation and path simplification are bypassed for the
generated loop. Spiral XY smoothing is disabled while AeroWing is active, even
if enabled in a saved profile, because it can confuse the two sides of the fin.
The existing SpiralVase Z ramp and bottom/top extrusion transitions remain in
use. Deposition at the junctions requires physical validation. The prototype is
intended for constant sections; adhesion and support on tapered/twisted wings
have not been validated. The direct connection replaces the final portion of
the exterior skin within one extrusion spacing of each attachment.

## Rebuilding

After editing sources, rebuild only the application from the existing build
directory:

```sh
cmake --build build --target BambuStudio -j 3
./build/src/bambu-studio
```

Keep `-j` at roughly one job per 3 GB of free RAM: with the precompiled header,
a single compile job peaks at 2.5–3 GB, and when memory runs out the compiler is
killed or the desktop stalls. With 13–16 GB of RAM, use `-j 2` or `-j 3`. Avoid
re-running `cmake -S . -B build ...` unless a CMakeLists file changed: every
configure run stamps a new build time into `libslic3r_version.h`, which forces a
rebuild of the whole of libslic3r and the GUI (about an hour at `-j 3`).

## Regression tests

Enable the tests once with `cmake -S . -B build -DSLIC3R_BUILD_TESTS=ON` (this
reconfigures, see above), then:

```sh
cmake --build build --target aero_wing_tests -j 3
ctest --test-dir build -R '^aero_wing_tests$' --output-on-failure
```

Tests cover single and multiple holes, holes chained along Y, holes closer to
the skin than two line widths (flat and sloping skins, square and round holes)
and rejection closer than one, preservation of hole perimeters, multiple fins,
grid spacing and coverage at height, the direct connection and remaining skin,
flow preserved on segmented skins, winding direction, segmented loops, rejected
geometry, negligible tip fragments (separate islands and pieces split off by a
thin neck) and their warning, continuous extrusion through the SpiralVase
postprocessor and the full G-code exporter, sliced cube perimeters and
invalidation when the angle, spacing or mode changes. They also cover bonded
tips on flat, sloping and curved skins and under a hole, priorities between
stiffeners, hole ties (including a hole close to the skin, and switching them on
in a sliced object), and automatic placement: the main stiffener on the
thickest station of a tapered, swept wing, spacing, fewer stiffeners toward the
tip, the tilt limit, a smooth turn toward a swept tip in front of a hinge, a
hinged control surface stiffened on its own with spanwise stiffeners only,
straight diagonal stiffeners at both angles across the main part, each running
up to the leading edge or the hinge, a rod standing in for nearby stiffeners
only where it is tied, and a sliced lofted wing whose planned stiffeners are all
built, ignoring a second grid, and invalidated by each new setting, and
spanwise and diagonal spacings that move only their own stiffeners. Lightening
holes are covered by the stubs on both sides of a hole along the same passes, a
full fin where a stub would not fit, planned holes in diagonal stiffeners only
(none in a spanwise layout) with flanges, solid crossings, rounded bottoms and
45° tops, and a sliced wing with a diagonal grid and holes. The servo cover is
covered by ties from both skins to a socket closer than an ordinary fin fits,
ranges kept for the cover's own stiffeners, finding the hinge and the cover's
radius below it (and no cover where the hinge starts at the root or near the
tip), and a sliced wing with a cover under a living hinge, with a manual grid
and a diagonal grid, and a warning where there is no cover.
