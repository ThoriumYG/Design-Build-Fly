/* [Wing] */
// [%]
wing_spar_position = 25; // [20:1:40]
// [-]
wing_ellipticity = 1.5; // [1:0.01:3]
// [-]
wing_taper_ratio = 0.3; // [0.05:0.01:1]
// [mm]
wing_li = 200; // [50:0.1:300]
// [mm]
wingspan = 1300; // [400:1:2200]
// [%]
wing_airfoil_camber = 2; // [0:6]
// [%]
wing_airfoil_camber_pos = 40; //[20:10:80]
// [%]
wing_airfoil_thickness = 12; // [6:20]
// [°]
wing_washout = -2; // [-10:0.1: -1]
// [mm] - Vector
spar_length = [700,300,100,0,0];

/* [Tailplane] */
TP_type = 0; // [0:Conventional, 1:T-Tail, 2:V-Tail]
// [%]
HTP_spar_position = 30; // [20:1:40]
// [-]
HTP_ellipticity = 1.5; // [1:0.01:3]
// [-]
HTP_taper_ratio = 0.3; // [0.05:0.01:1]
// [mm]
HTP_li = 100; // [20:0.1:300]
// [mm]
HTP_proj_span = 300; // [500]
// [%]
HTP_airfoil_thickness = 9; // [6:20]
// [°]
HTP_dihedral = 20; // [0: 60]
// [°]
HTP_incidence = 3; // [-5:1:5]
// distance LE_wing to LE_HTP [mm]
HTP_x_position = 750; // [500:800]

// [%]
VTP_spar_position = 30; // [20:1:40]
// [-]
VTP_ellipticity = 1.5; // [1:0.01:3]
// [-]
VTP_taper_ratio = 0.3; // [0.05:0.01:1]
// [mm]
VTP_li = 100; // [20:0.1:300]
// [mm]
VTP_length = 150; // [500]
// [%]
VTP_airfoil_thickness = 9; // [6:20]

/* [Component Selection] */
motor_id = 0; // [0:A30-22 S, 1:A30-28 S, 2:A30-12 M, 3:A30-16 M, 4:A30-14 L]
propeller_id = 0; // [0:APC 8x6, 1:APC 8x8, 2:APC 9x6, 3:APC 9x7.5, 4:APC 9x9]
battery_id = 0; //[0:1800mAh 50C, 1:2200mAh 20C, 2:2200mAh 50C]

/* [Landing Gear] */
landing_gear_type = 0; // [0:tricycle, 1:taildragger]
main_landing_gear_id = 0; // [0:small, 1:medium, 2:large]
main_landing_gear_position = 40; // [-200, -160, -120, 40, 80, 120]
nose_landing_gear_position = -200; // [-200, -160, -120]

/* [Display Options] */
team_color = 7; // [1: blue, 2:green, 3:cyan, 4:red, 5:purple, 6:yellow, 8:orange, 7:gray ]
precision = 0; // [0:Testing, 1:Preview, 2:Rendering]
exploded=0; //[0:false, 1:true]
show_fuselage=1; //[1:true, 0:false]

/* [Aircraft Control and Flight Mechanics] */
// [°]
wing_pitch = 3; // [-10:1: 10]
// [°]
wing_roll=0; // [-10:1:10]
// center of gravity position rel. LE_wing [mm]
x_CG = 0; // [0:0.1:300]
// neutral point position rel. LE_wing [mm]
x_NP = 0; // [0:0.1:300]
// 
show_CG_and_NP=0; //[0:false, 1:true]

/* [Hidden] */
include <fixed_values.scad>
use <naca.scad>
use <misc.scad>
$fs = fss[precision];
n_spanwise = spanwise_ns[precision];
n_spanwise_TP = round(n_spanwise/2);
n_airfoil = airfoil_ns[precision];
propeller_n_radial = n_spanwise_TP; 
propeller_n_airfoil = round((n_airfoil + 1) / 2 - 1);
propeller_diameter_in = propeller_dias[propeller_id];
propeller_pitch_in = propeller_pitchs[propeller_id];
color_b = team_color % 2;
color_g = ((team_color - color_b)/2) % 2;
color_r = ((team_color - color_g*2 - color_b)/4) % 2;
colors = [
    [.9, .5, .25] // orange
];
part_color = team_color>7? colors[team_color-8] : [for (rgb = [color_r, color_g, color_b]) rgb * .5 + .25];
wing_NACA = NACA_def(wing_airfoil_camber, wing_airfoil_camber_pos, wing_airfoil_thickness);
track_width=landing_gear_track_widths[main_landing_gear_id];
LG_height = landing_gear_heights[main_landing_gear_id];
wingspan_applied = wingspan - fuselage_width;