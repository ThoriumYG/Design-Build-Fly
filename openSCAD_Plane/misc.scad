
module plot(x,y,z=0) {
    translate([x,y,z])
    sphere(1,$fn=12);
}
function super_ellipse(y, sep=2, lambda=0.2) = (
    (1 - y ^ sep * (1 - lambda ^ sep)) ^ (1 / sep)
);
module draw_cylinder(P1, P2,r=1) {
    vector = [P2.x - P1.x, P2.y - P1.y, P2.z - P1.z];
    length = norm(vector);
    angle_x = atan2(norm([vector.x, vector.y]), vector.z);
    angle_z = atan2(vector.x, vector.y);
    translate(v = P1){
        rotate([0,0,-angle_z])
        {
            rotate([-angle_x,0,0])
            {
                cylinder(h=length,r=r);
            }
        }
    } 
};
function bezier(p0,p1,p2,n=0) =let(
    n_steps=max(4,(n==0)?10:n),
    deltat=1/n_steps
    ) [for (t=[0:deltat:1]) pow(1-t,2)*p0+2*(1-t)*t*p1+pow(t,2)*p2];