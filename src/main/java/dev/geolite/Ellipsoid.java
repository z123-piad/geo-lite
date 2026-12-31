package dev.geolite;

import static java.lang.Math.*;

/** 椭球几何参数。参考框架与历元转换须另行指定。 */
public enum Ellipsoid {
    WGS84(298.257223563), CGCS2000(298.257222101);

    public final double a, b, f, e2;
    Ellipsoid(double inverseFlattening) {
        a = 6378137.0;
        f = 1 / inverseFlattening;
        b = a * (1 - f);
        e2 = f * (2 - f);
    }
    public Ecef toEcef(Geo point) {
        return toCartesian(point.lon(), point.lat(), point.height(), null, 0);
    }

    /** In-place longitude (°), latitude (°), height (m) to ECEF X, Y, Z (m).
     * Offset counts elements and count counts triples. Only successful triples change. */
    public void toEcef(double[] data, int offset, int count) {
        int end = Batch.end(data, offset, count, 3), i = offset;
        try {
            for (; i < end; i += 3)
                toCartesian(data[i], data[i+1], data[i+2], data, i);
        } catch (IllegalArgumentException ex) {
            throw Batch.failure((i - offset) / 3, ex);
        }
    }

    Ecef toCartesian(double lon, double lat, double height, double[] out, int i) {
        if (out != null) Geo.check(lon, lat, height);
        double phi = toRadians(lat), lambda = toRadians(lon);
        double s = sin(phi), n = a / sqrt(1 - e2*s*s);
        double r = (n + height) * cos(phi);
        return Ecef.result(r*cos(lambda), r*sin(lambda), (n*(1-e2)+height)*s, out, i);
    }

    public Geo fromEcef(Ecef point) {
        return fromCartesian(point.x(), point.y(), point.z(), null, 0);
    }

    /** Inverse of {@link #toEcef(double[], int, int)} with the same slice and error rules. */
    public void fromEcef(double[] data, int offset, int count) {
        int end = Batch.end(data, offset, count, 3), i = offset;
        try {
            for (; i < end; i += 3)
                fromCartesian(data[i], data[i+1], data[i+2], data, i);
        } catch (IllegalArgumentException | ArithmeticException ex) {
            throw Batch.failure((i - offset) / 3, ex);
        }
    }

    Geo fromCartesian(double x, double y, double z, double[] out, int index) {
        if (out != null) Ecef.check(x, y, z);
        double xy2 = x*x + y*y;
        double p = xy2 < Double.MIN_NORMAL || !Double.isFinite(xy2) ? hypot(x, y) : sqrt(xy2);
        double r2 = xy2+z*z;
        double r = Double.isFinite(r2) ? sqrt(r2) : hypot(p,z);
        if (r < a*e2) throw new IllegalArgumentException("Ambiguous near Earth center");
        if (p == 0) return Geo.result(0, copySign(90,z), abs(z)-b, out, index);
        if (!Double.isFinite(r)) throw new IllegalArgumentException("ECEF magnitude overflow");
        // Iterate the normal direction (u, v) with lengths scaled by r. This avoids
        // trigonometric functions in the loop and stays well conditioned at the poles.
        double u = p/r, w = z/r, v = w/(1-e2), c = a*e2/r, u2 = u*u;
        // One Newton step for a near-surface or orbital point. Far inside the
        // ellipsoid keep the conservative fixed-point iteration and its limit.
        if (c < 0.01) {
            double d2 = u2 + (1-e2)*v*v;
            double q = c/sqrt(d2);
            v += ((w-v) + q*v)/(1 - q*u2/d2);
        }
        for (int i=0; i<12; i++) {
            double next = w + c*v/sqrt(u2 + (1-e2)*v*v);
            if (abs(next-v) < 2e-15) {
                double phi = atan2(next, u), norm = sqrt(u2 + next*next);
                double sn = next/norm;
                double h = p*(u/norm) + z*sn - a*sqrt(1-e2*sn*sn);
                return Geo.result(toDegrees(atan2(y,x)), toDegrees(phi), h, out, index);
            }
            v = next;
        }
        throw new ArithmeticException("ECEF inverse did not converge");
    }
}
