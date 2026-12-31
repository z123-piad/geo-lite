package dev.geolite;

import static java.lang.Math.*;

/** All inputs must use the same projected CRS. Rings need not repeat the first point. */
public final class Planar {
    private Planar() {}
    public enum Position { OUTSIDE, INSIDE, BOUNDARY }
    public static double distance(Grid a,Grid b) {return hypot(b.east()-a.east(),b.north()-a.north());}
    public static double azimuth(Grid a,Grid b) {
        double x=b.east()-a.east(), y=b.north()-a.north();
        return x==0 && y==0 ? Double.NaN : (toDegrees(atan2(x,y))+360)%360;
    }
    public static Grid offset(Grid a,double degrees,double meters) {
        double az=toRadians(degrees);
        return new Grid(a.east()+meters*sin(az),a.north()+meters*cos(az));
    }
    public static double length(Grid... points) {
        double d=0;
        for(int i=1;i<points.length;i++) d+=distance(points[i-1],points[i]);
        return d;
    }
    public static double perimeter(Grid... ring) {
        requireRing(ring);
        return length(ring)+distance(ring[0],ring[ring.length-1]);
    }
    private static void requireRing(Grid[] ring) {
        if(ring.length<3)throw new IllegalArgumentException("Need at least three vertices");
    }
    /** Triangulate relative to vertex 0 to avoid cancellation with large zone prefixes. */
    public static double signedArea(Grid... ring) {
        requireRing(ring);
        double x=ring[0].east(),y=ring[0].north(),sum=0,err=0;
        for(int i=2;i<ring.length;i++) {
            Grid a=ring[i-1],b=ring[i];
            double term=(a.east()-x)*(b.north()-y)-(a.north()-y)*(b.east()-x)-err;
            double next=sum+term;err=(next-sum)-term;sum=next;
        }
        return sum/2;
    }
    public static double area(Grid... ring) {return abs(signedArea(ring));}
    private static double fraction(Grid p,Grid a,double dx,double dy) {
        double d=dx*dx+dy*dy;
        return d==0?0:max(0,min(1,((p.east()-a.east())*dx+(p.north()-a.north())*dy)/d));
    }
    public static Grid closest(Grid p,Grid a,Grid b) {
        double x=b.east()-a.east(),y=b.north()-a.north(),t=fraction(p,a,x,y);
        return new Grid(a.east()+t*x,a.north()+t*y);
    }
    public static double segmentDistance(Grid p,Grid a,Grid b) {
        double x=b.east()-a.east(),y=b.north()-a.north(),t=fraction(p,a,x,y);
        return hypot((p.east()-a.east())-t*x,(p.north()-a.north())-t*y);
    }
    public static Position locate(Grid p,double tolerance,Grid... ring) {
        requireRing(ring);
        if(!Double.isFinite(tolerance)||tolerance<0)throw new IllegalArgumentException("Invalid tolerance");
        boolean in=false;
        Grid a=ring[ring.length-1];
        for(Grid b:ring){
            if(segmentDistance(p,a,b)<=tolerance)return Position.BOUNDARY;
            if((a.north()>p.north())!=(b.north()>p.north()) &&
                p.east()-a.east()<(b.east()-a.east())*(p.north()-a.north())/(b.north()-a.north())) in=!in;
            a=b;
        }
        return in?Position.INSIDE:Position.OUTSIDE;
    }
}
