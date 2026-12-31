// ============================================================================
// Berggren Lambda_AC N=2 acoustic stepped tube -- parametric OpenSCAD model
// ----------------------------------------------------------------------------
// Round 29 Track 5 (H5A) created this model; Round 30 Track 5 refined it:
//   * minimum wall thickness raised to 2.4 mm (was 2.0 mm),
//   * constant outer radius = wide_radius + wall (18.4 mm) so that every bore
//     step is backed by solid material and the revolved cross-section is a
//     simple (non-self-intersecting) polygon -- the Round-29 profile stepped
//     the outer radius at the same axial position as the bore, which leaves
//     the narrow and wide wall rings disconnected in the r-z cross-section
//     and is not a manifold solid,
//   * two clean end flange couplers with six M3-clearance through holes,
//   * geometric validation assertions for wall, flange, bolt-hole clearance.
// Units: millimetres.
//
// Exact Lambda_AC N=2 layer fractions (round28_photonic_tmm.py,
// round28/track5-fractal-filter.md):
//   fractions = [1/5, 1/20, 1/12, 1/6, 1/10, 1/15, 1/3]   (sum = 1)
// Multiplying by total length 300 mm gives the layer lengths:
//   lengths_mm = [60, 15, 25, 50, 30, 20, 100]  (sum = 300 mm)
//
// Material assignment:
//   H = cyl (IFS {A,C} cylinders) = NARROW bore, inner radius  8 mm (D=16 mm)
//   L = gap (deleted B-branch gaps) = WIDE bore, inner radius 16 mm (D=32 mm)
//   Area ratio A_L/A_H = (16/8)^2 = 4; acoustic impedance ratio Z_L/Z_H = 1/4.
//
// Geometry: one hollow straight-through stepped tube with a single connected
// wall and end flanges, built by rotate_extrude() of one simple closed
// cross-section polygon (r,z) and subtracting clean through-holes for the
// flange bolts.  Bolt circles are placed outside the widest bore + wall so no
// hole ever touches the acoustic bore.
//
// Suggested export (with OpenSCAD installed):
//   openscad -o berggren_n2_acoustic_tube.stl berggren_n2_acoustic_tube.scad
//   openscad -o berggren_n2_cutaway.stl -D 'show_cutaway=true' berggren_n2_acoustic_tube.scad
// ============================================================================

// ---------------------------- parameters -----------------------------------
$fn = 96;                       // circular resolution

// Minimum wall thickness (>= 2.4 mm for a printable FDM wall).  The narrow
// sections get a thicker wall because the outer radius is constant.
min_wall_thickness = 2.4;      // mm
wall_thickness     = 2.4;      // mm (>= 2.4 mm printable minimum)

narrow_radius      = 8.0;      // mm, H (cyl) inner radius  -> diameter 16 mm
wide_radius        = 16.0;     // mm, L (gap) inner radius  -> diameter 32 mm
total_length_mm    = 300.0;    // mm, 30 cm prototype

// N=2 exact lengths in mm (fractions * 300 mm)
lengths_mm = [60.0, 15.0, 25.0, 50.0, 30.0, 20.0, 100.0];

// Inner radius of each layer (H=narrow, L=wide, alternating H L H L H L H)
inner_radii_mm = [
    narrow_radius, wide_radius, narrow_radius, wide_radius,
    narrow_radius, wide_radius, narrow_radius
];

// Constant outer radius of the tube body: keeps every bore step connected and
// guarantees at least min_wall_thickness everywhere (exactly 2.4 mm at L).
outer_radius = wide_radius + min_wall_thickness;   // 18.4 mm

// Flange couplers at both ends (through-holes, clear of the acoustic bore)
flange_thickness          = 6.0;    // mm
flange_outer_radius       = 26.0;   // mm
flange_bolt_circle_radius = 21.0;   // mm
flange_bolt_hole_diameter = 3.4;    // mm (M3 clearance)
flange_bolt_count         = 6;

show_cutaway = false;               // true -> 180-degree half tube
cutaway_angle = show_cutaway ? 180 : 360;

// ---------------------------- validations ---------------------------------
n_layers = len(lengths_mm);

assert(n_layers == 7, "Lambda_AC N=2 must have exactly 7 layers");
assert(len(inner_radii_mm) == n_layers,
       "inner_radii_mm must match lengths_mm");
assert(min_wall_thickness >= 2.4,
       "minimum wall thickness must be >= 2.4 mm");
assert(outer_radius > wide_radius,
       "outer radius must exceed widest bore radius");
assert(flange_thickness > 0,
       "flange thickness must be positive");
assert(flange_outer_radius > outer_radius,
       "flange must protrude beyond the tube body");
assert(flange_bolt_circle_radius - flange_bolt_hole_diameter / 2 > wide_radius,
       "bolt holes must clear the widest bore");
assert(flange_bolt_circle_radius + flange_bolt_hole_diameter / 2
       < flange_outer_radius,
       "bolt holes must stay inside the flange rim");
assert(wide_radius == 2 * narrow_radius,
       "N=2 radius ratio must be 2 for area ratio 4");

// ---------------------------- helper functions ----------------------------
function sum_list(v, i = 0, acc = 0) =
    i >= len(v) ? acc : sum_list(v, i + 1, acc + v[i]);

// prefix_sums([l0,l1,...]) = [0, l0, l0+l1, ..., total]
function prefix_sums(v, i = 0, acc = 0) =
    i >= len(v) ? [acc]
                 : concat([acc], prefix_sums(v, i + 1, acc + v[i]));

// inner bore profile points [radius, z] from z = L back to z = 0,
// including the annular shoulders at every bore step.
function inner_pts(radii, zs, i) =
    i < 0 ? []
    : concat([[radii[i], zs[i + 1]],
               [radii[i], zs[i]]],
             inner_pts(radii, zs, i - 1));

// ---------------------------- derived geometry ----------------------------
zs = prefix_sums(lengths_mm);
total_length = sum_list(lengths_mm);
assert(abs(total_length - total_length_mm) < 1e-9,
       "Layer lengths must sum to total_length_mm (300 mm)");

// Simple closed cross-section polygon (r,z), traced anticlockwise:
//   left flange outer face -> left flange top -> tube body outer wall ->
//   right flange -> end face at z=L -> inner stepped bore back to z=0 ->
//   closing end face at z=0.
wall_profile = concat(
    [[flange_outer_radius, 0],
     [flange_outer_radius, flange_thickness],
     [outer_radius, flange_thickness],
     [outer_radius, total_length_mm - flange_thickness],
     [flange_outer_radius, total_length_mm - flange_thickness],
     [flange_outer_radius, total_length_mm]],
    inner_pts(inner_radii_mm, zs, n_layers - 1)
);

echo(str("Berggren Lambda_AC N=2 acoustic tube (Round 30 refinement)"));
echo(str("layers = ", n_layers, " ; total length = ", total_length, " mm"));
echo(str("lengths_mm = ", lengths_mm));
echo(str("inner radii mm = ", inner_radii_mm));
echo(str("inner diameters mm = ",
         [for (i = [0 : n_layers - 1]) 2 * inner_radii_mm[i]]));
echo(str("area ratio A_L/A_H = ",
         (inner_radii_mm[1] * inner_radii_mm[1]) /
         (inner_radii_mm[0] * inner_radii_mm[0])));
echo(str("min wall thickness = ", min_wall_thickness,
         " mm ; outer radius = ", outer_radius, " mm"));
echo(str("flange: thickness = ", flange_thickness,
         " mm ; outer radius = ", flange_outer_radius,
         " mm ; bolt circle = ", flange_bolt_circle_radius,
         " mm ; holes = ", flange_bolt_count, " x dia ",
         flange_bolt_hole_diameter, " mm"));
echo(str("cutaway_angle = ", cutaway_angle, " deg"));

// ---------------------------- model ----------------------------------------
module flange_bolt_holes(z_center) {
    for (a = [0 : flange_bolt_count - 1]) {
        ang = 360 * a / flange_bolt_count;
        translate([flange_bolt_circle_radius * cos(ang),
                   flange_bolt_circle_radius * sin(ang),
                   z_center - flange_thickness / 2 - 1.0])
            cylinder(h = flange_thickness + 2.0,
                     d = flange_bolt_hole_diameter, $fn = 32);
    }
}

module berggren_n2_tube() {
    difference() {
        rotate_extrude(angle = cutaway_angle, convexity = 10)
            polygon(points = wall_profile);
        // Through-holes in both end flanges (z overrun of 1 mm each side
        // guarantees a clean boolean cut with no coplanar faces).
        flange_bolt_holes(flange_thickness / 2);
        flange_bolt_holes(total_length_mm - flange_thickness / 2);
    }
}

berggren_n2_tube();
