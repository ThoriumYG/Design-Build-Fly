
/* [Hidden] */
include <fixed_values.scad>

module motor(length){
    rotate([0,-90,0]){
    color([1,1,1]*.5)cylinder(h=motor_shaft_length,d=motor_shaft_diameter,$fs=min($fs,2));
    color([1,1,1]*.2){
        translate([0,0,-8])cylinder(h=8,d1=motor_diameter, d2=motor_diameter-7.2,$fs=min($fs,2));
        translate([0,0,-length+3])cylinder(h=5,d=motor_diameter,$fs=min($fs,2));
        translate([0,0,-length])cylinder(h=3,d2=motor_diameter,d1=motor_diameter-10,$fs=min($fs,2));    
        translate([0,0,-length-6])cylinder(h=6,d=11,$fs=min($fs,2));
    }
    color([1,0,1])translate([0,0,-length+8])cylinder(h=length-16,d=motor_diameter,$fs=min($fs,2));
    }
};
module single_cable(d=4,r=20,l=100,angle=120){
    translate([-r,0,0])union(){
        rotate_extrude(angle=angle)
        translate([r,0,0])circle(d=d); 
        rotate([0,0,angle])translate([r,0,0])rotate([-90,0,0])cylinder(h=max(0,l-angle/180*PI*r),d=d);
    }
}
module connector(r=20,l=100,angle=120,size=[8.1,16,15.5]){

    translate([-r,0,0])
    rotate([0,0,angle])
    translate([r,max(0,l-angle/180*PI*r)+size.y/2,0])color([.7,.7,.1])cube(size,center=true);
}
module cable(d=4,r=20,l=100,angle=120,connector_size=[8.1,16,15.5]){
    translate([0,0,connector_size.z/4])color([.7,.1,.1])single_cable(d=d,r=r,l=l,angle=angle);
    translate([0,0,-connector_size.z/4])color([1,1,1]*.2)single_cable(d=d,r=r,l=l,angle=angle);
    connector(r=r,l=l,angle=angle,size=connector_size);
}
module battery(size,d=4,l=100,angle=160,connector_size=[8.1,16,15.5]) {
    rotate([90,0,180]){
        color([1,1,1]*.7)cube(size=size,center=true);
        translate([size.x/2,-size.y/2+d,0])rotate([0,0,-90])cable(d=d,r=size.y/2,l=l,angle=angle,connector_size=connector_size);
    }
}

motor(27);
battery([100,30,20]);