include <fixed_values.scad>
include <misc.scad>

module wheel(width, diameter, axis=3){
    rotate([90,0,0]){
        difference() {
            union(){                
                color([1,1,1]*.9){                        
                    for (rot=[0,180]){
                        rotate([rot,0,0])translate([0,0,width/4])
                            cylinder(h=width/4,d1=diameter-width, d2=10);
                    };
                    cylinder(h = width/2, d=diameter-width,center=true);
                };            
                color([.05,.05,.05])
                rotate_extrude(convexity = 10)
                translate([(diameter-width)/2,0,0])
                circle(r = width/2);
            };
            cylinder(h = 2*width, d = axis, center=true);
        };
    };
};
module MLG_assembly(track_width, height, depth, wheel_width, wheel_diameter, axis=3, thickness=2) {
    main_landing_gear(track_width = track_width, height = height, depth = depth, thickness=thickness, axis=axis);
    
    for (rot=[0,180])
    {
        rotate([0,0,rot]){
            translate([0,track_width/2-thickness,-height])axis(wheel_width+thickness+5,axis);
            translate([0,track_width/2+wheel_width/2+1,-height])wheel(width=wheel_width,diameter=wheel_diameter,axis=axis);
        }
    }
}
module main_landing_gear(track_width, height, depth, thickness=2, axis=3){
    r = min(height*.9, track_width*.4);
    n = round(r*PI/2/$fs/4)*2;
    dalpha = 90/n;
    l = tan(dalpha/2)*2*(r);
    rotate([0,-90,0])
    color([1.1,1,1]*.3){
        difference() {
            union(){
                for (rot=[0,180])
                {

                    rotate([rot,0,0]){
                        translate([-r,track_width/2-r,0])
                        {
                            rotate_extrude(angle=90)
                            translate([r-thickness/2,0,])
                            square([thickness,depth],center=true);
                        };
                        translate([-r,track_width/2-thickness,-depth/2])
                        mirror([1,0,0])
                        cube([height-r+10, thickness, depth]);
                    };
                };
                translate([-thickness/2,0,0])cube([thickness,track_width-2*r,depth],center=true);
            };
            translate([-height,0,0])rotate([90,0,0])cylinder(d=axis,h=track_width+10,center=true,$fn=15);
        };
    };
};
module nose_landing_gear(height,wheel_diameter, wheel_width, axis=3){
    Points = [
        [20,0,0],
        [0,0,0],
        [0,0,-height+wheel_diameter/2+wheel_width/2+axis/2+1],
        [0,wheel_width/2+axis/2+1,-height+wheel_diameter/2],
        [0, wheel_width/2+axis/2+1, -height],
        [0, -wheel_width/2-axis/2-4, -height],
    ];
    color([1,1,1.2]*.5){
        for (ii=[0:len(Points)-2]){
            draw_cylinder(P1 = Points[ii], P2 = Points[ii+1],r=axis/2,$fs=min($fs,1));
            if (ii>0){
                translate(Points[ii])sphere(r=axis/2,$fs=min($fs,1));
            };
        };
    };
};
module NLG_assembly(height, wheel_width, wheel_diameter, axis=3){
    nose_landing_gear(height = height, wheel_diameter = wheel_diameter, wheel_width = wheel_width,axis=axis);
    translate([0,0,-height])wheel(diameter=wheel_diameter,width=wheel_width,axis=axis);
};

module axis(l,d){
    color([1,1,1.2]*.5){
        rotate([-90,0,0]){
            cylinder(h=l,d=d,$fn=15);
            mirror([0,0,1])cylinder(h=d,d=2*d,$fs=min($fs,1));
        };
    };
};
module tricycle(track_width, wheelbase, height, depth, wheel_width, wheel_diameter, axis=3, thickness=2){
    translate([-wheelbase,0,0])NLG_assembly(height=height,wheel_diameter=wheel_diameter,wheel_width=wheel_width,axis=axis);
    MLG_assembly(track_width = track_width, height = height, depth = depth, wheel_width = wheel_width, wheel_diameter = wheel_diameter,axis=axis,thickness=thickness);
};
// wheel(10, 60);
// axis(30,3);
// main_landing_gear(track_width = 190, height = 95, depth = 25);
tricycle(track_width=190, wheelbase=250,height=95, depth=25, wheel_width=12, wheel_diameter=63, axis=3, thickness=2);
