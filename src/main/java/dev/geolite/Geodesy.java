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
        double f=el.f, l=toRadians(Geo.wrap(q.lon()-p.lon()));
        if(p.lat()==q.lat() && (l==0 || abs(p.lat())==90))return new Line(0,Double.NaN);
        if(q.lat()==-p.lat() && (abs(l)==PI || abs(p.lat())==90))
            throw new ArithmeticException("Antipodal azimuth is ambiguous");
        double u1=atan((1-f)*tan(toRadians(p.lat()))), u2=atan((1-f)*tan(toRadians(q.lat())));
        double s1=sin(u1),c1=cos(u1),s2=sin(u2),c2=cos(u2),lambda=l;
        for(int i=0;i<100;i++) {
            double x=c2*sin(lambda),y=c1*s2-s1*c2*cos(lambda);
            double s=hypot(x,y),c=s1*s2+c1*c2*cos(lambda),sigma=atan2(s,c);
            double sa=c1*x/s, ca2=max(0,1-sa*sa);
            double m=ca2<1e-15?0:c-2*s1*s2/ca2;
            double k=f/16*ca2*(4+f*(4-3*ca2));
            double next=l+(1-k)*f*sa*(sigma+k*s*(m+k*c*(2*m*m-1)));
            if(abs(next-lambda)<1e-14) {
                double u=ca2*el.e2/(1-el.e2);
                double d=el.b*a(u)*(sigma-correction(b(u),s,c,m));
                return new Line(d,(toDegrees(atan2(x,y))+360)%360);
            }
            lambda=next;
        }
        throw new ArithmeticException("Vincenty inverse did not converge near antipodes");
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
        double d=0;
        for(int i=1;i<points.length;i++)d+=inverse(el,points[i-1],points[i]).meters();
        return d;
    }
}
