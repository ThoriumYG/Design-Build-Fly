
include <fixed_values.scad>
use <naca.scad>
use <misc.scad>

function propeller_cR(x) = (
 - 0.1309276415019346 + 2.353141687174118 * x - 5.4974378820352054 * x^2 + 5.385065227170272 * x^3 - 2.082241803603945 * x^4

);


module propeller_blade(diameter_in, pitch_in, n_steps, n_airfoil, alpha_0=8){
    radius = diameter_in * 25.4 / 2;
    pitch = pitch_in * 25.4;
    neutral_pos = 0.6;
    NACA = 1415;
    y_rel = [.1:.9/n_steps:1];
    c_R = [for (y = y_rel) propeller_cR(y)];
    c = [for (cr = c_R) cr * radius];
    y_abs = [for (y=y_rel) y * radius];
    washout = [for (y = y_abs) - atan(pitch / y / 2 / PI) - alpha_0];
    {
        union() {
                for (ii = [1:n_steps]){
                    naca_section(NACA, c[ii-1], c[ii], y_abs[ii-1], y_abs[ii], washout[ii-1], washout[ii], spar_pos=neutral_pos, n=n_airfoil, t_TE=0.01);
                }
            };
        };
}

module create_propeller(diameter_in, pitch_in, n_steps, n_airfoil, alpha_0, n_blades = 2){
    union(){
        for (ii = [1:n_blades]){
            rotate(ii/n_blades * 360, [0,0,1]){
                propeller_blade(diameter_in, pitch_in, n_steps, n_airfoil, alpha_0=alpha_0);
            }
        }
    }
}

module spinner(diameter, height,top_dia=0){
    top_radius=(top_dia==0)?0.025*diameter:top_dia/2;
    color([1,1,1]*.8)rotate_extrude()polygon(concat([[0,height],[0,0]],bezier([diameter/2,0],[diameter*.4+top_radius*.2,height*.7], [top_radius,height],round(norm([diameter/2, height])/$fs))));
}

module create_prop_assembly(diameter_in, pitch_in, n_steps, n_airfoil, alpha_0, n_blades, spinner_dia, spinner_length, rotation=true){
    union(){
        translate(v = [0, 0, diameter_in * .5]) 
        {
            color([1.2,1,1]*.2)create_propeller(diameter_in = diameter_in, pitch_in = pitch_in, n_steps = n_steps, n_airfoil = n_airfoil, alpha_0 = alpha_0, n_blades=n_blades);
            if (rotation) {color("black")rotate_extrude()translate([diameter_in*25.4/2,0,0])square([.5,.5]);};
        };
        spinner(spinner_dia, spinner_length);
    };
}

// propeller_blade(diameter_in = propeller_diameter_in, pitch_in = propeller_pitch_in, n_steps = propeller_n_radial, n_airfoil = propeller_n_airfoil, alpha_0 = propeller_alpha_0);
create_propeller(diameter_in = 9, pitch_in = 9, n_steps = 51, n_airfoil = 51, alpha_0 = 0, n_blades=2);
// $fs=50;
spinner(40,40,5);
// rotate([0,0,0]){
// create_prop_assembly(
//     diameter_in = 9, pitch_in = 4.5, n_steps = 10, n_airfoil = 21, alpha_0 = propeller_alpha_0, n_blades=propeller_n_blades, spinner_dia = spinner_diameter, spinner_length = spinner_length
// );
// };
// rotate_extrude()polygon(concat([[0,20],[0,0]],bezier([10,0],[9,12], [.5,20])));