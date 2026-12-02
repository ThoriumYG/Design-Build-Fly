// [%]
spar_position = 30; // [20:1:40]
ellipticity = 1.5; // [1:0.01:3]
taper_ratio = 0.3; // [0.1:0.01:1]
// [mm]
li = 200; // [50:0.1:300]
// [mm]
wingspan = 1300; // [2000]
// [%]
airfoil_camber = 2; // [0:6]
// [%]
airfoil_camber_pos = 40; //[20:10:80]
// [%]
airfoil_thickness = 12; // [6:20]
// [°]
washout = 2; // [1:0.1: 10]
precision = 1; // [0:Testing, 1:Preview, 2:Rendering]

/* [Hidden] */
spanwise_ns = [5, 20, 50];
airfoil_ns = [21, 71, 151];
n_spanwise = spanwise_ns[precision];
n_airfoil = airfoil_ns[precision];
spar_pos = spar_position/100;
sep = ellipticity;
lambda = taper_ratio;
s = wingspan / 2;
use <misc.scad>

use <vector_operations.scad>

function naca_thickness(x, t,l,t_TE=0.8) = (
    5 * t * (0.2969 * x^.5 - 0.1260 * x - 0.3516 * x ^ 2 + 0.2843 * x ^ 3 - 0.1036 * x ^ 4) + t_TE / 2 / l * x ^ 4
);
function NACA_thickness(x, NACA,l,t_TE=0.8) = (
    naca_thickness(x, naca_def(NACA)[2],l, t_TE)
);
function NACA_camber(x, NACA) = (
    naca_camber(x, naca_def(NACA)[0], naca_def(NACA)[1])
);
function naca_camber(x, m, p) = ( 
    x<=p ?
     m/p^2 * ( 2*p*x - x^2) 
     : 
     m/(1-p)^2 * ((1-2*p) + 2*p*x - x^2)
);
function NACA_theta(x, NACA) = (
    naca_theta(x, naca_def(NACA)[0], naca_def(NACA)[1])
);
function naca_theta(x, m, p) = atan(
    x<=p ?
     2*m/p^2 * ( p - x) 
     : 
     2*m/(1-p)^2 * (p-x)
);

module drawthickness(t,l,t_TE=0.8) {
    for (xi=[0:0.001:1]){
        plot(xi*l, naca_thickness(xi, t, l, t_TE=t_TE)*l);
        plot(xi*l, -naca_thickness(xi, t, l, t_TE=t_TE)*l);
        if (xi == 1){
            echo(naca_thickness(xi, t, l, t_TE=t_TE)*2);
        }
    }
}
module drawcamber(m, p, l) {
    
    for (xi=[0:.001:1]){
        plot(xi*l, naca_camber(xi, m=m,p=p)*l);
    }
}
module drawtheta(m, p, l) {
    
    for (xi=[0:.001:1]){
        plot(xi*l, naca_theta(xi, m=m,p=p));
    }
}
module drawnaca(NACA,l,t_TE=0.8,n=51) {
    for (alpha=[-1:2/(n-1):1]){
        xi = 1-cos(alpha*90);
        if (alpha <= 0) 
        {
            plot(xu(xi, NACA, l, t_TE),0, yu(xi, NACA, l, t_TE));
            }
        else
            plot(xl(xi, NACA, l, t_TE),0, yl(xi, NACA, l, t_TE));
    }
  
}
function naca_coo(x, NACA, l, y, spar_pos=0.3, t_TE=0.8) = [
    x_naca(x, NACA, l, t_TE) - l * spar_pos,
    y,
    y_naca(x, NACA, l, t_TE) - l * NACA_camber(spar_pos, NACA)
];
function naca_poly_line(x, NACA, l, spar_pos=0.3, t_TE=0.8, offset=0) = [
    naca_coo(x=x,NACA=NACA,l=l,y=0,spar_pos=spar_pos,t_TE=t_TE).z + offset,
    naca_coo(x=x,NACA=NACA,l=l,y=0,spar_pos=spar_pos,t_TE=t_TE).x,
];
function twisted_naca_coo(x, NACA, l, y, spar_pos=0.3, alfa=0, t_TE=0.8) = let(
    coo = naca_coo(x,NACA,l,y,spar_pos,t_TE)
)
[
    cos(alfa) * coo.x - sin(alfa) * coo.z,
    y,
    sin(alfa) * coo.x + cos(alfa) * coo.z,
];
function naca_def(NACA) = [
    floor(NACA/1000)/100,
    max(0.001,floor(NACA/100)/10 - floor(NACA/1000)),
    NACA/100 - floor(NACA/100)
];
function NACA_def(camber, camber_position, airfoil_thickness) = (
    floor(camber) * 1000 + floor(camber_position/10)*100 + floor(airfoil_thickness)
);
function x_naca(x,NACA,l,t_TE=0.8) = let(
    t = NACA_thickness(abs(x), NACA, l, t_TE),
    theta = NACA_theta(abs(x), NACA)
    )(
    l*(abs(x) - sign(x) * t * sin(theta))
);
function y_naca(x,NACA,l,t_TE=0.8) = (
    l*(naca_camber(abs(x), naca_def(NACA)[0], naca_def(NACA)[1]) + sign(x) * naca_thickness(abs(x), naca_def(NACA)[2], l, t_TE) * cos(naca_theta(abs(x), naca_def(NACA)[0], naca_def(NACA)[1])))
);
NACA = NACA_def(airfoil_camber, airfoil_camber_pos, airfoil_thickness);

module naca_section(NACA, l0, l1, y0, y1, alfa0=0, alfa1=0, spar_pos=0.3, t_TE=0.8, n=51){
    xlist = 
    (unique(concat([-spar_pos,spar_pos],
    [for (x = [-1:2/(n-1):1]) (1-abs(cos(x*90))^(1)) * sign(x)]
    )))
    ;
    m = len(xlist);
    points0 = [for (x = xlist)  twisted_naca_coo(x, NACA, l0, y0, alfa=alfa0, t_TE=t_TE, spar_pos=spar_pos)];
    points1 = [for (x = xlist)  twisted_naca_coo(x, NACA, l1, y1, alfa=alfa1, t_TE=t_TE, spar_pos=spar_pos)];
    points = concat(points0, points1);
    faces = [[for (x = [0:1:m-1]) x], each [ for (x = [1:1:m]) [x%m, x%m+m, (x+1)%m+m, (x+1)%m]], [for (x = [m-1:-1:0]) x+m]];
    polyhedron(points = points, faces = faces, convexity=0);
};
y_rel = [for (alpha = [0: 90/n_spanwise:90]) sin(alpha)];
l = [for (y = y_rel) super_ellipse(y, sep, lambda) * li];
washouts = [for (y=y_rel) y*washout];
y_abs = [for (y=y_rel) y * s];
// rotate([90,0,0])
{
    color([0,0,1])
    difference() {
        {union() {
            for (ii = [1:n_spanwise]){
                naca_section(NACA, l[ii-1], l[ii], y_abs[ii-1], y_abs[ii], washouts[ii-1], washouts[ii], spar_pos=spar_pos);
            }
        // drawnaca(NACA,200);
        // naca_section(NACA, 200,150,[0,0,0], [10,100,0]);
        // naca_section(NACA, 150,100,[10,100,0], [20,150,0]);
        // naca_section(NACA, 100,10,[20,150,0], [30,170,0]);
        };}
        // translate([60,0,5])
        // {
        //     rotate([-90,0,0]){
        //         cylinder(h = 200, r = 5, center=true);
        //     }
        // }

    }
}