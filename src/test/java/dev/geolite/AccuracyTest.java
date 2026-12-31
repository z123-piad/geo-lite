package dev.geolite;

import org.junit.jupiter.api.Test;
import java.nio.file.*;
import static dev.geolite.Ellipsoid.*;
import static java.lang.Math.*;
import static org.junit.jupiter.api.Assertions.*;

class AccuracyTest {
    private static double d(String[] row,int i){return Double.parseDouble(row[i]);}
    private static final class MaxError {
        private double value;
        private int row;
        void observe(double error, int line) {
            assertTrue(Double.isFinite(error), () -> "Non-finite error at row " + line);
            if (row==0 || error>value) {
                value=error;
                row=line;
            }
        }
        void check(String unit, double limit) {
            System.out.printf(java.util.Locale.ROOT, "%s=%.10g(row %d) ", unit, value, row);
            assertTrue(value < limit, () -> unit + " exceeded at row " + row + ": " + value);
        }
    }

    @Test void projections() throws Exception {
        checkProjections("projection.csv", 1840);
    }
    @Test void projectionDomainEdges() throws Exception {
        checkProjections("projection-edges.csv", 140);
    }
    private void checkProjections(String file, int rows) throws Exception {
        MaxError metres=new MaxError(), degrees=new MaxError();
        int count=0,code=0;
        Projection p=null;
        for(String row:Files.readAllLines(Path.of("src/test/resources", file))){
            String[] v=row.split(",");
            int epsg=Integer.parseInt(v[0]);
            if(code!=epsg){code=epsg;p=Projection.epsg(code);}
            var geo=new Geo(d(v,1),d(v,2));
            var grid=new Grid(d(v,3),d(v,4));
            var result=p.forward(geo);
            var inverse=p.inverse(grid);
            double[] batch={geo.lon(),geo.lat(),grid.east(),grid.north()};
            p.transform(batch,0,1,false);
            p.transform(batch,2,1,true);
            assertEquals(result.east(),batch[0],row);
            assertEquals(result.north(),batch[1],row);
            assertEquals(inverse.lon(),batch[2],row);
            assertEquals(inverse.lat(),batch[3],row);
            count++;
            metres.observe(Planar.distance(result,grid),count);
            degrees.observe(max(abs(Geo.wrap(inverse.lon()-geo.lon())),abs(inverse.lat()-geo.lat())),count);
        }
        assertEquals(rows,count);
        System.out.printf("%s n=%d ",file,count);
        metres.check("max_m",1e-6);
        degrees.check("max_deg",1e-10);
        System.out.println();
    }
    @Test void earth() throws Exception {
        MaxError position=new MaxError(), height=new MaxError(), distance=new MaxError();
        MaxError azimuth=new MaxError(), endpoint=new MaxError();
        int count=0;
        for(String row:Files.readAllLines(Path.of("src/test/resources/earth.csv"))){
            String[] v=row.split(",");var el=Ellipsoid.valueOf(v[0]);
            Geo start=new Geo(d(v,1),d(v,2),d(v,3));
            Ecef ref=new Ecef(d(v,4),d(v,5),d(v,6)), xyz=el.toEcef(start);
            count++;
            position.observe(hypot(hypot(xyz.x()-ref.x(),xyz.y()-ref.y()),xyz.z()-ref.z()),count);
            Geo back=el.fromEcef(ref);
            double[] batch={start.lon(),start.lat(),start.height(),ref.x(),ref.y(),ref.z()};
            el.toEcef(batch,0,1);
            el.fromEcef(batch,3,1);
            assertArrayEquals(new double[]{xyz.x(),xyz.y(),xyz.z(),back.lon(),back.lat(),back.height()},batch,row);
            assertEquals(start.lon(),back.lon(),1e-10);assertEquals(start.lat(),back.lat(),1e-10);
            height.observe(abs(start.height()-back.height()),count);
            Geo other=new Geo(d(v,7),d(v,8));
            var line=Geodesy.inverse(el,start,other);
            assertEquals(line.meters(),Geodesy.length(el,start,other),1e-9);
            assertEquals(line.meters(),Geodesy.length(el,new double[]{start.lon(),start.lat(),other.lon(),other.lat()},0,2),1e-9);
            distance.observe(abs(line.meters()-d(v,10)),count);
            azimuth.observe(abs(Geo.wrap(line.azimuth()-d(v,9))),count);
            endpoint.observe(Geodesy.haversine(Geodesy.destination(el,start,d(v,9),d(v,10)),other),count);
        }
        assertEquals(240,count);
        System.out.printf("earth.csv n=%d ",count);
        position.check("XYZ_m",1e-6);
        height.check("h_m",1e-6);
        distance.check("distance_m",0.001);
        azimuth.check("azimuth_deg",1e-7);
        endpoint.check("endpoint_m",0.001);
        System.out.println();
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
