

/* [Hidden] */
include <fixed_values.scad>
use <naca.scad>

module tail_boom(){
    color([1.1,1,1]*.3)rotate([0,90,0])cylinder(1000, r=fuselage_tail_boom_radius,$fs=min($fs,2));

}

module fuselage_half_block(){
    translate([-fuselage_spinner_transition,0,-10])
    {
        rotate([90,0,0])
        linear_extrude(height = fuselage_width/2)
        polygon([
            [fuselage_spinner_transition,fuselage_front_height],
            [fuselage_spinner_transition,0],
            [fuselage_length,0],
            [fuselage_length-tan(fuselage_rear_angle)*fuselage_total_height,fuselage_total_height],
            [fuselage_front_length+tan(fuselage_front_angle) * (fuselage_total_height - fuselage_front_height), fuselage_total_height],
            [fuselage_front_length, fuselage_front_height]
            ]);
        translate([fuselage_length,0,0])intersection() {
            rotate([0,-fuselage_rear_angle,0])translate([0, -fuselage_width/2 + fuselage_rear_radius, 0]) {
                cylinder(fuselage_total_height*3, r = fuselage_rear_radius,center=true);
                };
            rotate([90,0,0])linear_extrude(height = fuselage_width/2)
            polygon([
                [0,0],
                [-tan(fuselage_rear_angle)*fuselage_total_height,fuselage_total_height],
                [1000, fuselage_total_height],
                [1000, 0]
                ]);
        };
        translate([fuselage_front_length,0,fuselage_front_height])canopy();
    };
};
module fuselage_spinner_transition_block(){
    translate(v = [-fuselage_spinner_transition/2,0,fuselage_front_height/2-10]) rotate([0,90,0])
    intersection(){
        cylinder(fuselage_spinner_transition,d2=norm([fuselage_width,
        fuselage_front_height]),d1=spinner_diameter,center=true);
        cube([fuselage_front_height,fuselage_width,fuselage_spinner_transition],center=true);
    };
};
module fuselage_block(){
    translate([fuselage_spinner_transition,0,-fuselage_front_height/2+10])
    {
        color([0.3,0.3,0.3]){
            difference() {
                union(){
                    fuselage_half_block();
                    mirror([0,1,0]) fuselage_half_block();
                    fuselage_spinner_transition_block();
                };
                tail_boom();
            };
        };
    };
};
fuselage_block();
module canopy(){
    l=170;
    h = fuselage_total_height-fuselage_front_height;
    r = (l^2 + h^2)/(2*h);
    intersection()
    {

        translate([-l/2,0,h/2])cube([l,fuselage_width,h],center=true);
        translate([0,0,-r+h])rotate([90,0,0])cylinder(h=fuselage_width,r=r,center=true);
    }
}
// canopy();