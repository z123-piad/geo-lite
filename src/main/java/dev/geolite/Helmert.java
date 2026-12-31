package dev.geolite;

import static java.lang.Math.*;
import static java.util.Objects.requireNonNull;

/** EPSG 1033 position-vector small-angle convention. Translation in m, rotation in arcsec, scale in ppm. */
public final class Helmert {
    public static final Helmert IDENTITY = new Helmert(0,0,0,0,0,0,0);
    private final double dx,dy,dz,x,y,z,k,det;
    public Helmert(double dx, double dy, double dz, double rx, double ry, double rz, double ppm) {
        this.dx=dx; this.dy=dy; this.dz=dz;
        x=toRadians(rx/3600); y=toRadians(ry/3600); z=toRadians(rz/3600); k=1+ppm*1e-6;
        det = 1 + x*x + y*y + z*z;
        if (!Double.isFinite(dx+dy+dz+x+y+z+k) || k<=0) throw new IllegalArgumentException("Invalid parameters");
    }
    public Ecef apply(Ecef p) {
        return shift(p.x(), p.y(), p.z(), false, null, 0);
    }
    public Ecef undo(Ecef p) {
        return shift(p.x(), p.y(), p.z(), true, null, 0);
    }
    private Ecef shift(double a, double b, double c, boolean inverse, double[] out, int i) {
        if (!inverse)
            return Ecef.result(dx+k*(a-z*b+y*c), dy+k*(z*a+b-x*c), dz+k*(-y*a+x*b+c), out, i);
        // Exact inverse of the linearized rotation matrix, not a sign-flipped approximation.
        double u=(a-dx)/k, v=(b-dy)/k, w=(c-dz)/k;
        double dot=x*u+y*v+z*w;
        return Ecef.result((u+z*v-y*w+x*dot)/det, (v-z*u+x*w+y*dot)/det,
                (w+y*u-x*v+z*dot)/det, out, i);
    }
    public Geo transform(Geo point, Ellipsoid source, Ellipsoid target) {
        return target.fromEcef(apply(source.toEcef(point)));
    }
    public Geo reverse(Geo point, Ellipsoid source, Ellipsoid target) {
        return source.fromEcef(undo(target.toEcef(point)));
    }

    /** In-place ECEF X/Y/Z (metres). Offset counts elements, count counts points. */
    public void apply(double[] xyz, int offset, int count) {
        convert(xyz, offset, count, false, null, null);
    }

    /** In-place inverse of {@link #apply(double[], int, int)}. */
    public void undo(double[] xyz, int offset, int count) {
        convert(xyz, offset, count, true, null, null);
    }

    /** In-place longitude (°), latitude (°), height (m). Only completed triples change. */
    public void transform(double[] data, int offset, int count, Ellipsoid source, Ellipsoid target) {
        convert(data, offset, count, false, requireNonNull(source), requireNonNull(target));
    }

    /** Target to source. Pass the ellipsoids in the same order as for transform. */
    public void reverse(double[] data, int offset, int count, Ellipsoid source, Ellipsoid target) {
        convert(data, offset, count, true, requireNonNull(target), requireNonNull(source));
    }

    private void convert(double[] data, int offset, int count, boolean inverse, Ellipsoid from, Ellipsoid to) {
        int end = Batch.end(data, offset, count, 3);
        for (int i = offset; i < end; i += 3) {
            double a = data[i], b = data[i+1], c = data[i+2];
            try {
                if (from == null) {
                    Ecef.check(a, b, c);
                    shift(a, b, c, inverse, data, i);
                } else {
                    from.toCartesian(a, b, c, data, i);
                    shift(data[i], data[i+1], data[i+2], inverse, data, i);
                    to.fromCartesian(data[i], data[i+1], data[i+2], data, i);
                }
            } catch (IllegalArgumentException | ArithmeticException ex) {
                // Roll back this triple even if a later stage failed after writing ECEF.
                data[i] = a;
                data[i+1] = b;
                data[i+2] = c;
                throw Batch.failure((i - offset) / 3, ex);
            }
        }
    }
}
