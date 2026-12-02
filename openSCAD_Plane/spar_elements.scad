
P1 = [0,200,-10];
P2 = [0,200,-11];
use <naca.scad>
use <misc.scad>
use <vector_operations.scad>
include <fixed_values.scad>

function spar_coordinate(x_abs, y, offs, l, NACA, spar_pos, t_TE, sgn=1) = let(x_rel = x_abs/l + spar_pos, t=NACA_thickness(x_rel, NACA, l, t_TE) * l - offs, theta=NACA_theta(x_rel, NACA))[
    x_abs - sgn * t * sin(theta),
    y,
    l * NACA_camber(x_rel,NACA) + sgn * t * cos(theta) - l * NACA_camber(spar_pos, NACA)
];

function twisted_spar_coordinate(x_abs, y, offs, l, NACA, spar_pos, t_TE, sgn, alfa) = let(coo = spar_coordinate(x_abs, y, offs, l, NACA, spar_pos, t_TE, sgn)) [
    cos(alfa) * coo.x - sin(alfa) * coo.z,
    y,
    sin(alfa) * coo.x + cos(alfa) * coo.z 
];


module spar(spar_length, li, b, sep, lambda, NACA, n_spanwise, washout, spar_pos, t_TE=0.8){
    $fn=36;
    n_spars = len(remove_zeros(spar_length));
    s = b/2;
    y_abs = unique(concat(
        [for (alpha = [0: 90/n_spanwise:90]) sin(alpha) * s],
        spar_length
        ));
    l = [for (y = y_abs) super_ellipse(y/s, sep, lambda) * li];
    washouts = [for (y=y_abs) y/s*washout];
    color([0.1,0.1,0.1]){
        for (ii_pos = [1:len(y_abs)]){
            y_in = y_abs[ii_pos-1];
            n = len([for (y = spar_length) if (y > y_in) y]);
            if (n > 0 && y_in < s) {
                center = (n+1)%2/2;
                positions = [for (pos = [center-(n-1)/2:center+(n-1)/2]) pos];
                rel_offsets = [for (i = [1:n]) 1];
                abs_offsets = [for (ofs = rel_offsets) spar_diameter_nominal / 2];
                x_abs = [for (x = positions) x * spar_diameter_nominal];
                for (sgn = [-1, 1]){
                    for (ii_c = [0:n-1]){
                        coo = [for (ii_d = [-1,0]) twisted_spar_coordinate(
                            x_abs[ii_c], y_abs[ii_pos + ii_d], abs_offsets[ii_c], l[ii_pos + ii_d], NACA, spar_pos, t_TE, sgn, washouts[ii_pos + ii_d]
                        )];
                        draw_cylinder(P1 = coo[0], P2 = coo[1], r=(spar_diameter_nominal + spar_diameter_oversize)/4);
                    }
                }
            }
        }
    }

};

module spar_bottom(spar_length, li, b, sep, lambda, NACA, n_spanwise, washout, spar_pos, t_TE=0.8){
    n_spars = len(remove_zeros(spar_length));
    s = b/2;
    y_abs = unique(concat(
        [for (alpha = [0: 90/n_spanwise:90]) sin(alpha) * s],
        spar_length
        ));
    l = [for (y = y_abs) super_ellipse(y/s, sep, lambda) * li];
    washouts = [for (y=y_abs) -y/s*washout];

    $fn=72;
    union(){
        for (sgn = [-1, 1]){
            spar_coordinates = [
                for (ii_pos = [0:len(y_abs)-1])
                twisted_spar_coordinate(
                            x_abs=0, y=y_abs[ii_pos], offs=spar_diameter_oversize,l=l[ii_pos],NACA=NACA, spar_pos=spar_pos, t_TE=t_TE, sgn=sgn, alfa=washouts[ii_pos]
                        )
            ];
            for (ii_pos = [1:len(y_abs)-1])
            {
                y_out = y_abs[ii_pos];
                if (y_out <= min(max(spar_length), s)){
                    
                        draw_cylinder(P1 = spar_coordinates[ii_pos-1], P2 = spar_coordinates[ii_pos], r=.8);
                }
            }
        }
    }

};

module spar_cutout (spar_length, li, b, sep, lambda, NACA, n_spanwise, washout, spar_pos, t_TE=0.8) {
    n_spars = len(remove_zeros(spar_length));
    s = b/2;
    y_abs = unique(concat(
        [for (alpha = [0: 90/n_spanwise:90]) sin(alpha) * s],
        spar_length
        ));
    l = [for (y = y_abs) super_ellipse(y/s, sep, lambda) * li];
    washouts = [for (y=y_abs) -y/s*washout];
    union()
    {
        for (ii_pos = [1:len(y_abs)]){
            y_in = y_abs[ii_pos-1];
            n = len([for (y = spar_length) if (y > y_in) y]);
            if (n > 0 && y_in < s) {
                center = (n+1)%2/2;
                positions = [for (pos = [center-(n-1)/2:center+(n-1)/2]) pos];
                rel_offsets = concat(
                    [-5, tan(22.5), 1],
                    [for (i = [1:n]) 1],
                    [1, tan(22.5), -5]
                );
                abs_offsets = [for (ofs = rel_offsets) (ofs * spar_diameter_oversize + spar_diameter_oversize) / 2];
                x_abs = concat(
                    [for (delta = [1,1,tan(22.5)]) positions[0]* spar_diameter_nominal - delta * spar_diameter_oversize/2],
                    [for (x = positions) x * spar_diameter_nominal],
                    [for (delta = [tan(22.5),1,1]) positions[n-1]* spar_diameter_nominal + delta * spar_diameter_oversize/2]
                );
                m = n + 6;
                for (sgn = [-1, 1]){
                    coo = [for (ii_d = [-1,0]) each [for (ii_c = [0:m-1]) twisted_spar_coordinate(
                        x_abs[ii_c], y_abs[ii_pos + ii_d], abs_offsets[ii_c], l[ii_pos + ii_d], NACA, spar_pos, t_TE, sgn, washouts[ii_pos + ii_d]
                    )]];
                    faces = [
                        [for (x = [0:m-1]) x],
                        each [ for (x = [1:m]) [x%m, x%m+m, (x+1)%m+m, (x+1)%m]],
                        [for (x = [m-1:-1:0]) x+m]
                        ]; 
                    polyhedron(points = coo, faces = faces);
                }
            }
        }
    }
};

module shear_web(li, b, sep, lambda, NACA, n_spanwise, washout, spar_pos,t_TE=0.8 ){
    y_abs = [for (alpha = [0: 90/n_spanwise:90]) max(0.4,sin(alpha) * b / 2)];
    l = [for (y = y_abs) super_ellipse(y/b*2, sep, lambda) * li];
    t_rel = NACA_thickness(spar_pos, NACA, 1, t_TE=t_TE);
    theta = NACA_theta(spar_pos, NACA);
    union(){
        for (ii = [1:n_spanwise]){
            
            Points = [
                [t_rel * l[ii]   -.8-spar_diameter_oversize*0, y_abs[ii],   ],
                [t_rel * l[ii-1] -.8-spar_diameter_oversize*0, y_abs[ii-1], ],
                [
                    -t_rel * l[ii-1]+.8+spar_diameter_oversize*0
                , 
                y_abs[ii-1], ],
                
                [-t_rel * l[ii]  +.8+spar_diameter_oversize*0
                , y_abs[ii],   ],
            ];
            if (Points[0][0]>0){
            y_center = (y_abs[ii] + y_abs[ii-1])/2;
            washout_l = y_center / b * 2 * -washout;
                rotate([0,90- washout_l - theta]){
                    linear_extrude(height=cutout_thickness){polygon(points=Points);};
                }
            }
        };
    };
}


// shear_web(li = 200, b = 1700, NACA = 2412, n_spanwise = 5, washout = 5, spar_pos = .3);

spar_cutout(spar_length = [0, 50, 100, 200, 400, 800], li = 200, b = 1700, sep = 2, lambda = .1, NACA = 2412, n_spanwise = 50, washout = 5, spar_pos = .3);
// draw_cylinder(P1 = P1, P2 = P2);
// plot(P2.x, P2.y, P2.z);
// plot(P1.x, P1.y, P1.z);
color([0,0,0]){
spar(spar_length = [0, 50, 100, 200, 400, 800], li = 200, b = 1700, sep = 2, lambda = .1, NACA = 2412, n_spanwise = 50, washout = 5, spar_pos = .3);
};

spar_bottom(spar_length = [0, 50, 100, 200, 400, 800], li = 200, b = 1700, sep = 2, lambda = .1, NACA = 2412, n_spanwise = 50, washout = 5, spar_pos = .3);