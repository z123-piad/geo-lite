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
        double phi = toRadians(point.lat()), lambda = toRadians(point.lon());
        double s = sin(phi), n = a / sqrt(1 - e2*s*s);
        double r = (n + point.height()) * cos(phi);
        return new Ecef(r*cos(lambda), r*sin(lambda), (n*(1-e2)+point.height())*s);
    }
    public Geo fromEcef(Ecef point) {
        double p = hypot(point.x(), point.y()), z = point.z();
        if (hypot(p,z) < a*e2) throw new IllegalArgumentException("Ambiguous near Earth center");
        if (p == 0) return new Geo(0, copySign(90,z), abs(z)-b);
        double phi = atan2(z, p*(1-e2));
        for (int i=0; i<12; i++) {
            double s = sin(phi), n = a / sqrt(1-e2*s*s);
            double next = atan2(z + e2*n*s, p);
            if (abs(next-phi) < 2e-15) {
                // Project onto the surface normal to avoid dividing by cos(phi) at the poles.
                double sn = sin(next);
                double h = p*cos(next) + z*sn - a*sqrt(1-e2*sn*sn);
                return new Geo(toDegrees(atan2(point.y(),point.x())), toDegrees(next), h);
            }
            phi = next;
        }
        throw new ArithmeticException("ECEF inverse did not converge");
    }
}
