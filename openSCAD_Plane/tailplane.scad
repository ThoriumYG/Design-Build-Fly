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


use <wing.scad>

module TailPlaneScrew(w=8){
    $fn=36;
    cylinder(h=w,d=3.3,center=true);
    translate([0,0,w/2-2])cylinder(h=2+w+1,d=6);
    translate([0,0,-w/2-4])linear_extrude(7){polygon([for (n=[1:6])
        [cos(30+n*60), sin(30+n*60)]
    ]*3.2/cos(30));}
}

w=8;
h=14;
r=4.5;
ri = fuselage_tail_boom_radius+.1;
d_fixture = 25;
l_fixture = 2*r+d_fixture;
l = l_fixture;

function f_LE_HTP(HTP_li, HTP_spar_position, HTP_incidence) = HTP_li * HTP_spar_position * cos(HTP_incidence);
function f_LE_VTP(VTP_li, VTP_spar_position, TP_type, HTP_li, HTP_thickness, HTP_incidence) = VTP_li * VTP_spar_position - (spar_diameter_nominal + (1-TP_type*2)* HTP_li*HTP_thickness/100/2*sin(HTP_incidence));
function f_LE(HTP_li, HTP_spar_position, HTP_incidence, HTP_thickness, VTP_li, VTP_spar_position, TP_type) = TP_type==0 ? max(f_LE_VTP(VTP_li, VTP_spar_position, TP_type, HTP_li, HTP_thickness, HTP_incidence), f_LE_HTP(HTP_li, HTP_spar_position, HTP_incidence)) : TP_type==1 ? f_LE_VTP(VTP_li, VTP_spar_position, TP_type, HTP_li, HTP_thickness, HTP_incidence): f_LE_HTP(HTP_li, HTP_spar_position, HTP_incidence);

module TailPlaneAdaptorRemoval(HTP_li, HTP_spar_position,VTP_li, VTP_spar_position, TP_type, HTP_incidence,HTP_thickness){
    $fs = min($fs, 2);
    translate([-f_LE(HTP_li, HTP_spar_position, HTP_incidence, HTP_thickness, VTP_li, VTP_spar_position, TP_type),0,0])
    {
        // union()
        {
        translate([0,0,-10])cube([400,0.5,20],center=true);
        for (offset = [r, l_fixture-r]){
        translate([offset,0,-h+r])rotate([90,0,0])rotate([0,0,90])TailPlaneScrew(w=w);
        }
        rotate([0,90,0])cylinder(r=ri,h=400,center=true);}
    }
}

module TailPlaneAdaptor(HTP_li, HTP_spar_position,VTP_li, VTP_spar_position, TP_type, HTP_incidence,HTP_thickness, n=10, spar_pos=20){
    $fn=36;
    LE = f_LE(HTP_li, HTP_spar_position, HTP_incidence, HTP_thickness, VTP_li, VTP_spar_position, TP_type);
    xlist =    [for (x = [0:1/(n-1):1]) (1-abs(cos(x*90))^(1)) * sign(x)];
    translate([-LE,0,0])
    {  
        difference() 
        {
        union(){
        rotate([0,90,0]){
            rotate_extrude(angle=360, convexity=10){
                polygon(points=concat([for (x = xlist)  naca_poly_line(x, 12, l, spar_pos=0, offset=ri,t_TE=0.8)],[[0, l], [0, 0]]));
            };
        }
        rotate([-90,0,0])linear_extrude(w,center=true){polygon(concat([
            [0,h-r],
            [0,0],
            [l_fixture,0],
            [l_fixture,h-r],],
            [for (angle=[0:10:90])[d_fixture + r + cos(angle)*r, h-r+sin(angle)*r]],
            [for (angle=[0:10:90])[r - sin(angle)*r, h-r+cos(angle)*r]]
            ));};
        }
        }
    }
}
module Tail(li, b, sep, lambda, thickness, n_spanwise, n_airfoil, spar_pos, dihedral, part_color=0,rel_spar_length=[.8], exploded=0,t_TE=0.4) {
    NACA = thickness - 100*floor(thickness/100);
    vtail = dihedral > 70;
    union(){
    rotate(dihedral, [1,0,0]){
        translate([exploded * 100,exploded*50,0]){
            wing_creation(li = li, b = b, sep = sep, lambda = lambda, NACA = NACA, n_spanwise = n_spanwise, n_airfoil = n_airfoil, washout = 0, spar_pos = spar_pos, t_TE=t_TE,wing=false, spar_length=rel_spar_length*b/2, part_color=part_color);


            xlist =    [for (x = [0:1/((n_airfoil-1)/2 + 1):1]) (1-abs(cos(x*90))^(1)) * sign(x)];

            n = vtail ? 2 : 1;
            $fn=n_spanwise*n;
            rotate([-n*dihedral,0,0])
            rotate([0,90,0])
            rotate_extrude(angle=n*dihedral, convexity=10){
                polygon(points=[for (x = xlist)  naca_poly_line(x, NACA, li, spar_pos=spar_pos, offset=0,t_TE=t_TE)]);
            };
        }
    }
    }
}
module complete_VTail(li, b_proj, sep, lambda, thickness, n_spanwise, n_airfoil, spar_pos, dihedral, HTP_incidence=0, part_color=0, exploded=0) {
    module TP(){
        Tail(li = li, b = b_proj/cos(dihedral), sep = sep, lambda = lambda, thickness = thickness, n_spanwise = n_spanwise, n_airfoil = n_airfoil, spar_pos = spar_pos, dihedral = dihedral, part_color=part_color, exploded=exploded);
    }
    rotate([0,HTP_incidence,0]){
        union() {
            TP();
            mirror([0,1,0])TP();
        }
    }
}
module complete_CTail(
    HTP_li, HTP_b, HTP_sep, HTP_lambda, HTP_thickness, HTP_spar_pos,
    VTP_li, VTP_s, VTP_sep, VTP_lambda, VTP_thickness, VTP_spar_pos, 
    n_spanwise, n_airfoil, HTP_incidence=0, part_color=0, exploded=0){
        difference(){
        union(){
            complete_VTail(li = HTP_li, b_proj=HTP_b, sep=HTP_sep, lambda=HTP_lambda, thickness=HTP_thickness,spar_pos=HTP_spar_pos,dihedral=0,n_spanwise = n_spanwise, n_airfoil = n_airfoil, part_color=part_color,HTP_incidence=HTP_incidence,exploded=exploded);
            translate([spar_diameter_nominal + HTP_li*HTP_thickness/100/2*sin(HTP_incidence),0,0]){Tail(li = VTP_li, b=VTP_s*2, sep=VTP_sep, lambda=VTP_lambda, thickness=VTP_thickness,spar_pos=VTP_spar_pos,dihedral=90,n_spanwise = ceil(n_spanwise/2), n_airfoil = n_airfoil, part_color=part_color,exploded=exploded);}
        }
            TailPlaneAdaptorRemoval(HTP_li, HTP_spar_position,VTP_li, VTP_spar_position, TP_type, HTP_incidence,HTP_thickness);
        }
}
module complete_TTail(
    HTP_li, HTP_b, HTP_sep, HTP_lambda, HTP_thickness, HTP_spar_pos,
    VTP_li, VTP_s, VTP_sep, VTP_lambda, VTP_thickness, VTP_spar_pos, 
    n_spanwise, n_airfoil, part_color=0, HTP_incidence=0, exploded=0){
        union(){
            translate([0,0,VTP_s+100*exploded])
            complete_VTail(li = HTP_li, b_proj=HTP_b, sep=HTP_sep, lambda=HTP_lambda, thickness=HTP_thickness,spar_pos=HTP_spar_pos,dihedral=0,n_spanwise = n_spanwise, n_airfoil = n_airfoil, part_color=part_color,HTP_incidence=HTP_incidence);
            translate([spar_diameter_nominal- HTP_li*HTP_thickness/100/2*sin(HTP_incidence),0,0])
            Tail(li = VTP_li, b=VTP_s*2, sep=VTP_sep, lambda=VTP_lambda, thickness=VTP_thickness,spar_pos=VTP_spar_pos,dihedral=90,n_spanwise = ceil(n_spanwise/2), n_airfoil = n_airfoil, rel_spar_length=[1],part_color=part_color, exploded=exploded);
        }
}
module complete_Tail(
    TP_type, HTP_li, HTP_proj_span, HTP_ellipticity, HTP_taper_ratio, HTP_airfoil_thickness, HTP_spar_position,
    VTP_li, VTP_length, VTP_ellipticity, VTP_taper_ratio, VTP_airfoil_thickness, VTP_spar_position,
    n_spanwise, n_airfoil, HTP_dihedral, part_color=0, HTP_incidence=0,exploded=0
){
    translate([HTP_li*HTP_spar_position,0,0])color(part_color){
        difference() {
            union(){
                if (TP_type==0){
                complete_CTail(HTP_li = HTP_li, HTP_b = HTP_proj_span, HTP_sep = HTP_ellipticity, HTP_lambda = HTP_taper_ratio, HTP_thickness = HTP_airfoil_thickness, HTP_spar_pos = HTP_spar_position, VTP_li = VTP_li, VTP_s = VTP_length, VTP_sep = VTP_ellipticity, VTP_lambda = VTP_taper_ratio, VTP_thickness = VTP_airfoil_thickness, VTP_spar_pos = VTP_spar_position, n_spanwise = n_spanwise, n_airfoil = n_airfoil,part_color=part_color, HTP_incidence=HTP_incidence,exploded=exploded);
                }
                if (TP_type==1){
                    complete_TTail(HTP_li = HTP_li, HTP_b = HTP_proj_span, HTP_sep = HTP_ellipticity, HTP_lambda = HTP_taper_ratio, HTP_thickness = HTP_airfoil_thickness, HTP_spar_pos = HTP_spar_position, VTP_li = VTP_li, VTP_s = VTP_length, VTP_sep = VTP_ellipticity, VTP_lambda = VTP_taper_ratio, VTP_thickness = VTP_airfoil_thickness, VTP_spar_pos = VTP_spar_position, n_spanwise = n_spanwise, n_airfoil = n_airfoil,part_color=part_color, HTP_incidence=HTP_incidence,exploded=exploded);
                }
                if (TP_type==2){
                    complete_VTail(HTP_li, HTP_proj_span, HTP_ellipticity, HTP_taper_ratio, HTP_airfoil_thickness, n_spanwise_TP, n_airfoil, HTP_spar_position, HTP_dihedral,  HTP_incidence=HTP_incidence,part_color=part_color,exploded=exploded);}
                TailPlaneAdaptor(HTP_li=HTP_li,HTP_spar_position=HTP_spar_position,VTP_li=VTP_li,VTP_spar_position=VTP_spar_position,TP_type=TP_type,
                HTP_incidence=HTP_incidence,HTP_thickness=HTP_airfoil_thickness);
            };
            TailPlaneAdaptorRemoval(HTP_li, HTP_spar_position,VTP_li, VTP_spar_position, TP_type, HTP_incidence,HTP_airfoil_thickness);
        }
    }
}
complete_Tail(
    TP_type,
    HTP_li,HTP_proj_span,HTP_ellipticity,HTP_taper_ratio,HTP_airfoil_thickness,HTP_spar_position/100,
    VTP_li,VTP_length,VTP_ellipticity,VTP_taper_ratio,VTP_airfoil_thickness,VTP_spar_position/100,
    10,11,
    HTP_incidence=HTP_incidence,
    exploded=0
    );
