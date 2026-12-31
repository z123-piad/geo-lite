package dev.geolite;

import static java.lang.Math.*;

/** EPSG 1033 position-vector small-angle convention. Translation in m, rotation in arcsec, scale in ppm. */
public final class Helmert {
    public static final Helmert IDENTITY = new Helmert(0,0,0,0,0,0,0);
    private final double dx,dy,dz,x,y,z,k;
    public Helmert(double dx, double dy, double dz, double rx, double ry, double rz, double ppm) {
        this.dx=dx; this.dy=dy; this.dz=dz;
        x=toRadians(rx/3600); y=toRadians(ry/3600); z=toRadians(rz/3600); k=1+ppm*1e-6;
        if (!Double.isFinite(dx+dy+dz+x+y+z+k) || k<=0) throw new IllegalArgumentException("Invalid parameters");
    }
    public Ecef apply(Ecef p) {
        return new Ecef(dx+k*(p.x()-z*p.y()+y*p.z()),dy+k*(z*p.x()+p.y()-x*p.z()),dz+k*(-y*p.x()+x*p.y()+p.z()));
    }
    public Ecef undo(Ecef p) {
        // Exact inverse of the linearized rotation matrix, not a sign-flipped approximation.
        double u=(p.x()-dx)/k, v=(p.y()-dy)/k, w=(p.z()-dz)/k;
        double dot=x*u+y*v+z*w, d=1+x*x+y*y+z*z;
        return new Ecef((u+z*v-y*w+x*dot)/d,(v-z*u+x*w+y*dot)/d,(w+y*u-x*v+z*dot)/d);
    }
    public Geo transform(Geo point, Ellipsoid source, Ellipsoid target) {
        return target.fromEcef(apply(source.toEcef(point)));
    }
    public Geo reverse(Geo point, Ellipsoid source, Ellipsoid target) {
        return source.fromEcef(undo(target.toEcef(point)));
    }
}
