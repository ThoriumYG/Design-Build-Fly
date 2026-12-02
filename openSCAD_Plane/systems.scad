use <naca.scad>

module FCC(){
    translate([0,0,-1.5])color([.1,.1,.7]){cube([36,36,2], center=true);}
    translate([0,0,-.5]){
        color([.1,.1,.1]){
            cube([10,10,2]);
            }
    }
}
module GPS(){
    color([.5,.1,.5]){cube([20,20,10],center=true);}
};
module Receiver(){
    color([.2,.2,.2]){ cube([40,22,7],center=true);}
};
module ESC(){
    color([.2,.5,.2]){ cube([40,5,20],center=true);}
};
module Telemetry(){
    color([.2,.4,.2]){ cube([20,10,3],center=true);}
};
module Airspeed(h=100, li = 40){
    color([1,1,1]*.7){
        translate([0,0,h])rotate([0,-90,0])cylinder(h=60,d=5,$fn=15);
    }
    color([1,1,1]*.2){
        rotate([90,0,0])naca_section(NACA = 20, l0 = li, l1 = li*.7, y0 = 0, y1 = h+5);
    }
}
module Servo(){
    color([.6,.1,.1]){
        translate([0,-4,0])cube([10,8,30],center=true);
    }
    color([1,1,1]*.8){
        translate([0,7.5,0])cube([10,15,30],center=true);
        translate([0,-11.5,0])cube([10,7,30],center=true);
        translate([0,-15,-8.4])rotate([90,0,0])cylinder(h=3,d=8);
    }
        translate([0,-15,-8.4])rotate([90,0,0])Servo_Horn();
    
}
module Servo_Horn(l=20){
    color([.1,.1,.6]){
        difference(){
            union(){
                cylinder(h=8,d=10,$fn=15);
                translate([l,0,6])cylinder(h=2,d=6,$fn=15);
                translate([l/2,0,7])cube([l,6,2],center=true);
            }
            
                translate([l,0,6])cylinder(h=10,d=2,center=true,$fn=15);
        }
    }
}
Servo_Horn();
Servo();