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
        requireRing(ring.length);
        return length(ring)+distance(ring[0],ring[ring.length-1]);
    }
    private static void requireRing(int count) {
        if(count<3)throw new IllegalArgumentException("Need at least three vertices");
    }
    private static int validate(double[] xy, int offset, int count) {
        int end = Batch.end(xy, offset, count, 2);
        for (int i=offset; i<end; i++)
            if (!Double.isFinite(xy[i])) throw new IllegalArgumentException("Invalid grid point");
        return end;
    }
    /** Read east/north pairs (m). Offset is in doubles and count is in points. */
    public static double length(double[] xy, int offset, int count) {
        int end = validate(xy, offset, count);
        double d=0;
        for (int i=offset; i<end-2; i+=2) d+=hypot(xy[i+2]-xy[i],xy[i+3]-xy[i+1]);
        return d;
    }
    public static double perimeter(double[] xy, int offset, int count) {
        double d=length(xy,offset,count);
        requireRing(count);
        int last=offset+2*(count-1);
        return d+hypot(xy[last]-xy[offset],xy[last+1]-xy[offset+1]);
    }
    /** Triangulate relative to vertex 0 to avoid cancellation with large zone prefixes. */
    public static double signedArea(Grid... ring) {
        requireRing(ring.length);
        return signedArea(ring, null, 0, ring.length);
    }
    public static double signedArea(double[] xy, int offset, int count) {
        Batch.end(xy,offset,count,2);
        requireRing(count);
        Grid.check(xy[offset], xy[offset+1]);
        return signedArea(null, xy, offset, count);
    }
    private static double signedArea(Grid[] ring, double[] xy, int offset, int count) {
        double x=xy==null ? ring[0].east() : xy[offset];
        double y=xy==null ? ring[0].north() : xy[offset+1];
        double ax=0,ay=0,sum=0,err=0;
        for (int j=1; j<count; j++) {
            double bx=xy==null ? ring[j].east() : xy[offset+2*j];
            double by=xy==null ? ring[j].north() : xy[offset+2*j+1];
            if (xy!=null) Grid.check(bx,by);
            bx-=x; by-=y;
            double term=ax*by-ay*bx-err;
            double next=sum+term;err=(next-sum)-term;sum=next;
            ax=bx; ay=by;
        }
        return sum/2;
    }
    public static double area(Grid... ring) {return abs(signedArea(ring));}
    public static double area(double[] xy,int offset,int count) {return abs(signedArea(xy,offset,count));}
    private static double fraction(double x,double y,double dx,double dy) {
        double d=dx*dx+dy*dy;
        return d==0?0:max(0,min(1,(x*dx+y*dy)/d));
    }
    public static Grid closest(Grid p,Grid a,Grid b) {
        double x=b.east()-a.east(),y=b.north()-a.north();
        double t=fraction(p.east()-a.east(),p.north()-a.north(),x,y);
        return new Grid(a.east()+t*x,a.north()+t*y);
    }
    public static double segmentDistance(Grid p,Grid a,Grid b) {
        return segmentDistance(p.east()-a.east(),p.north()-a.north(),b.east()-a.east(),b.north()-a.north());
    }
    private static double segmentDistance(double x,double y,double dx,double dy) {
        double t=fraction(x,y,dx,dy);
        return hypot(x-t*dx,y-t*dy);
    }
    public static Position locate(Grid p,double tolerance,Grid... ring) {
        requireRing(ring.length);
        return locate(p.east(), p.north(), tolerance, ring, null, 0, ring.length);
    }
    /** Point classification for a ring of interleaved east/north coordinates. */
    public static Position locate(double east, double north, double tolerance, double[] xy, int offset, int count) {
        validate(xy,offset,count);
        requireRing(count);
        Grid.check(east,north);
        return locate(east, north, tolerance, null, xy, offset, count);
    }
    private static Position locate(double x, double y, double tolerance, Grid[] ring, double[] xy, int offset, int count) {
        if(!Double.isFinite(tolerance)||tolerance<0)throw new IllegalArgumentException("Invalid tolerance");
        boolean in=false;
        double ax=xy==null ? ring[count-1].east() : xy[offset+2*count-2];
        double ay=xy==null ? ring[count-1].north() : xy[offset+2*count-1];
        for (int j=0; j<count; j++) {
            double bx=xy==null ? ring[j].east() : xy[offset+2*j];
            double by=xy==null ? ring[j].north() : xy[offset+2*j+1];
            // Only nearby edges can be boundary hits. A remote edge can still cross the ray.
            if ((y-ay<=tolerance || y-by<=tolerance) && (ay-y<=tolerance || by-y<=tolerance)
                    && (x-ax<=tolerance || x-bx<=tolerance) && (ax-x<=tolerance || bx-x<=tolerance)
                    && segmentDistance(x-ax,y-ay,bx-ax,by-ay)<=tolerance) return Position.BOUNDARY;
            if ((ay>y)!=(by>y) && x-ax<(bx-ax)*(y-ay)/(by-ay)) in=!in;
            ax=bx; ay=by;
        }
        return in?Position.INSIDE:Position.OUTSIDE;
    }
}
