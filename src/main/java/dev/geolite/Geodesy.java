package dev.geolite;

import static java.lang.Math.*;

/** Surface distances ignore height. Azimuth is clockwise from north, in degrees. */
public final class Geodesy {
    private Geodesy() {}
    public record Line(double meters, double azimuth) {}
    private static double a(double u) { return 1+u/16384*(4096+u*(-768+u*(320-175*u))); }
    private static double b(double u) { return u/1024*(256+u*(-128+u*(74-47*u))); }
    private static double correction(double b,double s,double c,double m) {
        return b*s*(m+b/4*(c*(2*m*m-1)-b/6*m*(4*s*s-3)*(4*m*m-3)));
    }
    /** Vincenty inverse. Coincident points return azimuth NaN. Near antipodes may not converge. */
    public static Line inverse(Ellipsoid el,Geo p,Geo q) {
        double l = longitudeDifference(p.lon(), p.lat(), q.lon(), q.lat());
        if (Double.isNaN(l)) return new Line(0, Double.NaN);
        double t1=(1-el.f)*tan(toRadians(p.lat())), t2=(1-el.f)*tan(toRadians(q.lat()));
        double c1=1/sqrt(1+t1*t1), s1=t1*c1, c2=1/sqrt(1+t2*t2), s2=t2*c2;
        double du = reducedDelta(el, q.lat()-p.lat(), s1,c1,s2,c2);
        double lambda = solveLongitude(el.f, l, s1,c1,s2,c2, du);
        double sl=sin(lambda), cl=cos(lambda), x=c2*sl, y=north(du,sl,cl,s1,c1,s2,c2);
        double d=meters(el,x,y,cl,s1,c1,s2,c2);
        return new Line(d, d==0 ? Double.NaN : (toDegrees(atan2(x,y))+360)%360);
    }
    private static double longitudeDifference(double lon1,double lat1,double lon2,double lat2) {
        double l=toRadians(Geo.wrap(lon2-lon1));
        if (lat1==lat2 && (l==0 || abs(lat1)==90)) return Double.NaN;
        if (lat2==-lat1 && (abs(l)==PI || abs(lat1)==90))
            throw new ArithmeticException("Antipodal azimuth is ambiguous");
        return l;
    }
    // For close latitudes compute sin(U2-U1) from the original degree difference.
    // Subtracting the almost equal reduced-latitude products can round it to zero.
    private static double reducedDelta(Ellipsoid el,double degrees,double s1,double c1,double s2,double c2) {
        if (abs(degrees) >= 0.001) return c1*s2-s1*c2;
        return sin(toRadians(degrees))*sqrt((1-el.e2*c1*c1)*(1-el.e2*c2*c2))/(1-el.f);
    }
    private static double north(double du,double sl,double cl,double s1,double c1,double s2,double c2) {
        return cl>0.5 ? du + s1*c2*sl*sl/(1+cl) : c1*s2-s1*c2*cl;
    }
    private static double arc(double s, double c) {
        if (c <= 0 || s >= 0.01) return atan2(s,c);
        // For short arcs sigma = asin(s). The omitted term is below 4e-20 radians.
        double t = s*s;
        return s*(1 + t*(1.0/6 + t*(3.0/40 + t*(5.0/112))));
    }
    private static double solveLongitude(double f,double l,double s1,double c1,double s2,double c2,double du) {
        double lambda=l;
        for(int i=0;i<100;i++) {
            double sl, cl;
            // Taylor tails for |lambda| < 0.01 are below 3e-24 (sin) and 3e-21 (cos).
            if (abs(lambda) < 0.01) {
                double ll = lambda*lambda;
                sl = lambda*(1 - ll*(1.0/6 - ll*(1.0/120 - ll/5040)));
                cl = 1 - ll*(0.5 - ll*(1.0/24 - ll/720));
            } else {
                sl=sin(lambda);
                cl=cos(lambda);
            }
            double x=c2*sl, y=north(du,sl,cl,s1,c1,s2,c2);
            double s=sqrt(x*x+y*y), c=s1*s2+c1*c2*cl;
            if (s==0 && c>0) return lambda;
            double sigma=arc(s,c);
            double sa=c1*x/s, ca2=max(0,1-sa*sa);
            double m=ca2<1e-15?0:c-2*s1*s2/ca2;
            double k=f/16*ca2*(4+f*(4-3*ca2));
            double next=l+(1-k)*f*sa*(sigma+k*s*(m+k*c*(2*m*m-1)));
            if(abs(next-lambda)<1e-14) return next;
            lambda=next;
        }
        throw new ArithmeticException("Vincenty inverse did not converge near antipodes");
    }
    private static double meters(Ellipsoid el,double x,double y,double cl,double s1,double c1,double s2,double c2) {
        double s=sqrt(x*x+y*y);
        if (s==0) return 0;
        double c=s1*s2+c1*c2*cl,sa=c1*x/s,ca2=max(0,1-sa*sa);
        double m=ca2<1e-15?0:c-2*s1*s2/ca2, u=ca2*el.e2/(1-el.e2);
        return el.b*a(u)*(arc(s,c)-correction(b(u),s,c,m));
    }
    public static Geo destination(Ellipsoid el,Geo p,double azimuth,double meters) {
        if(!Double.isFinite(azimuth) || !(meters>=0 && meters<=4.1e7))throw new IllegalArgumentException("Invalid line");
        if(meters==0)return p;
        double alpha=toRadians(azimuth%360), f=el.f, u1=atan((1-f)*tan(toRadians(p.lat())));
        double s1=sin(u1),c1=cos(u1),sa=c1*sin(alpha),ca2=max(0,1-sa*sa);
        double sigma1=atan2(tan(u1),cos(alpha)), u=ca2*el.e2/(1-el.e2), B=b(u);
        double initial=meters/(el.b*a(u)),sigma=initial;
        for(int i=0;i<16;i++) {
            double s=sin(sigma),c=cos(sigma),m=cos(2*sigma1+sigma);
            double next=initial+correction(B,s,c,m);
            if(abs(next-sigma)<1e-14){
                double tmp=s1*s-c1*c*cos(alpha);
                double lat=atan2(s1*c+c1*s*cos(alpha),(1-f)*hypot(sa,tmp));
                double lambda=atan2(s*sin(alpha),c1*c-s1*s*cos(alpha));
                double k=f/16*ca2*(4+f*(4-3*ca2));
                double dl=lambda-(1-k)*f*sa*(sigma+k*s*(m+k*c*(2*m*m-1)));
                return new Geo(Geo.wrap(p.lon()+toDegrees(dl)),toDegrees(lat),p.height());
            }
            sigma=next;
        }
        throw new ArithmeticException("Vincenty direct did not converge");
    }
    /** Explicit fast spherical approximation, IUGG mean Earth radius in metres. */
    public static double haversine(Geo p,Geo q) {
        double s=sin(toRadians(q.lat()-p.lat())/2), t=sin(toRadians(Geo.wrap(q.lon()-p.lon()))/2);
        double h=s*s+cos(toRadians(p.lat()))*cos(toRadians(q.lat()))*t*t;
        return 12742017.6*asin(sqrt(min(1,h)));
    }
    public static double length(Ellipsoid el,Geo... points) {
        return length(el, points, null, 0, points.length);
    }
    /** Read interleaved longitude/latitude pairs (degrees) without creating Geo or Line objects. */
    public static double length(Ellipsoid el, double[] xy, int offset, int count) {
        Batch.end(xy, offset, count, 2);
        return length(el, null, xy, offset, count);
    }
    private static double length(Ellipsoid el, Geo[] points, double[] xy, int offset, int count) {
        double d=0, lon1=0, lat1=0, s1=0, c1=0;
        for (int j=0; j<count; j++) {
            int i=offset+2*j;
            double lon=xy==null ? points[j].lon() : xy[i];
            double lat=xy==null ? points[j].lat() : xy[i+1];
            if (xy!=null) Geo.check(lon,lat);
            double t=(1-el.f)*tan(toRadians(lat)), c=1/sqrt(1+t*t), s=t*c;
            if (j>0) {
                double l=longitudeDifference(lon1,lat1,lon,lat);
                if (!Double.isNaN(l)) {
                    double du=reducedDelta(el,lat-lat1,s1,c1,s,c);
                    double lambda=solveLongitude(el.f,l,s1,c1,s,c,du), sl=sin(lambda), cl=cos(lambda);
                    d+=meters(el,c*sl,north(du,sl,cl,s1,c1,s,c),cl,s1,c1,s,c);
                }
            }
            lon1=lon; lat1=lat; s1=s; c1=c;
        }
        return d;
    }
}
