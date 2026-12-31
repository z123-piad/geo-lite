package dev.geolite;

import org.junit.jupiter.api.Test;
import java.nio.file.*;
import static dev.geolite.Ellipsoid.*;
import static java.lang.Math.*;
import static org.junit.jupiter.api.Assertions.*;

class AccuracyTest {
    private static double d(String[] row,int i){return Double.parseDouble(row[i]);}
    @Test void projections() throws Exception {
        double maxM=0,maxDeg=0;
        int count=0,code=0;
        Projection p=null;
        for(String row:Files.readAllLines(Path.of("src/test/resources/projection.csv"))){
            String[] v=row.split(",");
            int epsg=Integer.parseInt(v[0]);
            if(code!=epsg){code=epsg;p=Projection.epsg(code);}
            var geo=new Geo(d(v,1),d(v,2));
            var grid=new Grid(d(v,3),d(v,4));
            var result=p.forward(geo);
            var inverse=p.inverse(grid);
            maxM=max(maxM,Planar.distance(result,grid));
            maxDeg=max(maxDeg,max(abs(Geo.wrap(inverse.lon()-geo.lon())),abs(inverse.lat()-geo.lat())));
            count++;
        }
        System.out.printf("projection n=%d max_m=%.10g max_deg=%.10g%n",count,maxM,maxDeg);
        assertEquals(1840,count);assertTrue(maxM<1e-6);assertTrue(maxDeg<1e-10);
    }
    @Test void earth() throws Exception {
        double maxXyz=0,maxH=0,maxD=0,maxAz=0,maxEnd=0;
        int count=0;
        for(String row:Files.readAllLines(Path.of("src/test/resources/earth.csv"))){
            String[] v=row.split(",");var el=Ellipsoid.valueOf(v[0]);
            Geo start=new Geo(d(v,1),d(v,2),d(v,3));
            Ecef ref=new Ecef(d(v,4),d(v,5),d(v,6)), xyz=el.toEcef(start);
            maxXyz=max(maxXyz,hypot(hypot(xyz.x()-ref.x(),xyz.y()-ref.y()),xyz.z()-ref.z()));
            Geo back=el.fromEcef(ref);
            assertEquals(start.lon(),back.lon(),1e-10);assertEquals(start.lat(),back.lat(),1e-10);
            maxH=max(maxH,abs(start.height()-back.height()));
            Geo other=new Geo(d(v,7),d(v,8));
            var line=Geodesy.inverse(el,start,other);
            maxD=max(maxD,abs(line.meters()-d(v,10)));
            maxAz=max(maxAz,abs(Geo.wrap(line.azimuth()-d(v,9))));
            maxEnd=max(maxEnd,Geodesy.haversine(Geodesy.destination(el,start,d(v,9),d(v,10)),other));
            count++;
        }
        System.out.printf("earth n=%d XYZ_m=%.10g h_m=%.10g distance_m=%.10g azimuth_deg=%.10g endpoint_m=%.10g%n",count,maxXyz,maxH,maxD,maxAz,maxEnd);
        assertEquals(240,count);assertTrue(maxXyz<1e-6 && maxH<1e-6);assertTrue(maxD<0.001 && maxAz<1e-7 && maxEnd<0.001);
    }
    @Test void batch(){
        var p=Projection.zone(CGCS2000,3,39,true);
        double[] xy={-1,117,0,116.3913,39.9075,100};
        var original=xy.clone();p.transform(xy,1,2,false);
        assertEquals(39500000,xy[1],1e-7);assertEquals(0,xy[2]);
        p.transform(xy,1,2,true);assertArrayEquals(original,xy,1e-10);
        assertThrows(IndexOutOfBoundsException.class,()->p.transform(xy,1,Integer.MAX_VALUE,true));
        assertThrows(IllegalArgumentException.class,()->p.inverse(new Grid(500000,0)));
        assertThrows(IllegalArgumentException.class,()->p.forward(new Geo(80,40)));
        assertEquals(39,Projection.zoneNumber(115.5,3));assertEquals(20,Projection.zoneNumber(114,6));
        assertEquals(114,Projection.epsg(4547).centralMeridian());
        assertEquals(117,Projection.epsg(4548).centralMeridian());
    }
    @Test void boundaries(){
        assertThrows(IllegalArgumentException.class,()->new Geo(Double.NaN,0));
        assertThrows(IllegalArgumentException.class,()->new Geo(0,91));
        assertThrows(IllegalArgumentException.class,()->WGS84.fromEcef(new Ecef(0,0,0)));
        assertEquals(-90,WGS84.fromEcef(new Ecef(0,0,-WGS84.b)).lat());
        assertEquals(0,Geodesy.inverse(WGS84,new Geo(180,0),new Geo(-180,0)).meters());
        assertEquals(222638.981586547,Geodesy.inverse(WGS84,new Geo(179,0),new Geo(-179,0)).meters(),1e-5);
        assertThrows(ArithmeticException.class,()->Geodesy.inverse(WGS84,new Geo(0,0),new Geo(179.999,0)));
        assertTrue(Geodesy.haversine(new Geo(0,0),new Geo(180,0))>20000000);
    }
    @Test void transform(){
        var transform=new Helmert(1,2,-3,0.1,-0.3,0.6,1.2);
        var start=new Geo(116,40,58.3);
        var target=transform.transform(start,WGS84,CGCS2000);
        var back=transform.reverse(target,WGS84,CGCS2000);
        assertEquals(start.lon(),back.lon(),1e-10);assertEquals(start.lat(),back.lat(),1e-10);
        assertEquals(start.height(),back.height(),1e-6);
        var p=new Ecef(1,0,0);assertTrue(new Helmert(0,0,0,0,0,1,0).apply(p).y()>0);
    }
    @Test void geometry(){
        Grid a=new Grid(39500000,4000000),b=new Grid(a.east()+3,a.north()),c=new Grid(b.east(),b.north()+4);
        assertEquals(6,Planar.area(a,b,c));assertEquals(12,Planar.perimeter(a,b,c,a));
        assertEquals(90,Planar.azimuth(a,b));assertEquals(4,Planar.segmentDistance(c,a,b));
        assertEquals(5,Planar.segmentDistance(a,c,c));assertEquals(b,Planar.closest(c,a,b));
        assertEquals(Planar.Position.BOUNDARY,Planar.locate(b,0,a,b,c));
        assertEquals(Planar.Position.INSIDE,Planar.locate(new Grid(a.east()+2,a.north()+1),0,a,b,c));
        assertEquals(Planar.Position.OUTSIDE,Planar.locate(new Grid(a.east()-1,a.north()),0,a,b,c));
    }
}
