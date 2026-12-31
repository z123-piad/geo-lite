package dev.geolite;

import org.junit.jupiter.api.Test;
import static dev.geolite.Ellipsoid.*;
import static org.junit.jupiter.api.Assertions.*;

class PathTest {
    @Test void shortVincentyArcsDoNotLoseTheirBearingOrFailAsAntipodes() {
        var a = new Geo(116,40);
        var b = new Geo(116.0000001,40.0000001);
        var line = Geodesy.inverse(WGS84, a, b);
        // PROJ 9.8.1 Geod.inv, WGS84
        assertEquals(0.014007427233477029, line.meters(), 1e-8);
        assertEquals(37.56294689885619, line.azimuth(), 1e-5);
        assertEquals(line.meters(), Geodesy.length(WGS84, a,b), 1e-12);
        for (int i=1; i<=899; i++) {
            double lat=i/10.0;
            var north = Geodesy.inverse(WGS84, new Geo(0,lat), new Geo(0,Math.nextUp(lat)));
            assertEquals(0, north.azimuth());
            assertTrue(north.meters()>0 && north.meters()<1e-7);
        }
    }

    @Test void arcsOnEitherSideOfTheShortDistanceThreshold() {
        Geo start = new Geo(116,40);
        for (double d : new double[]{0.001, 10, 1000, 63200, 64000, 100000, 19900000}) {
            Geo end = Geodesy.destination(CGCS2000, start, 15, d);
            assertEquals(d, Geodesy.inverse(CGCS2000, start, end).meters(), 0.001);
            assertEquals(d, Geodesy.length(CGCS2000, start, end), 0.001);
        }
    }

    @Test void planarArraysUseTheSameCoordinateOrderAndRingClosure() {
        double x = 39500000, y = 4000000;
        double[] xy = {7, x,y, x+3,y, x+3,y+4, x,y+4, 8};
        double[] saved = xy.clone();
        assertEquals(10, Planar.length(xy, 1, 4));
        assertEquals(14, Planar.perimeter(xy, 1, 4));
        assertEquals(12, Planar.area(xy, 1, 4));
        assertEquals(-12, Planar.signedArea(new double[]{x,y, x,y+4, x+3,y+4, x+3,y, x,y}, 0, 5));
        assertEquals(Planar.Position.INSIDE, Planar.locate(x+1,y+1,0,xy,1,4));
        assertEquals(Planar.Position.BOUNDARY, Planar.locate(x+1,y-0.125,0.125,xy,1,4));
        assertEquals(Planar.Position.OUTSIDE, Planar.locate(x+1,y-0.125,0.124,xy,1,4));
        assertEquals(Planar.Position.BOUNDARY, Planar.locate(x+3,y+4,0,xy,1,4));
        assertEquals(0, Planar.length(xy, xy.length, 0));
        assertArrayEquals(saved, xy);
        assertThrows(IllegalArgumentException.class, () -> Planar.area(xy, 1, 2));
        assertThrows(IllegalArgumentException.class, () -> Planar.locate(x,y,-1,xy,1,4));
        assertThrows(IndexOutOfBoundsException.class, () -> Planar.perimeter(xy, 1, 5));
        xy[5] = Double.NaN;
        assertThrows(IllegalArgumentException.class, () -> Planar.signedArea(xy, 1, 4));
        assertThrows(IllegalArgumentException.class, () -> Planar.length(xy, 1, 4));
        assertThrows(IllegalArgumentException.class, () -> Planar.locate(x,y,0,xy,1,4));
    }

    @Test void repeatedVerticesAndToleranceDoNotAlterRayCrossings() {
        Grid a = new Grid(1,1), b = new Grid(5,1), c = new Grid(5,5), d = new Grid(1,5);
        Grid[] ring = {a,b,b,c,d,a};
        assertEquals(Planar.Position.INSIDE, Planar.locate(new Grid(2,2), 0, ring));
        assertEquals(Planar.Position.BOUNDARY, Planar.locate(new Grid(2,1.125), .125, ring));
        assertEquals(Planar.Position.OUTSIDE, Planar.locate(new Grid(.875,.875), .125, ring));
        assertEquals(Planar.Position.BOUNDARY, Planar.locate(a, 0, ring));
    }

    @Test void concaveRingMatchesAnUnfilteredDistanceCheck() {
        double x = 39500000, y = 4000000;
        double[] xy = {x,y, x+8,y, x+8,y+8, x+4,y+3, x,y+8, x,y};
        Grid[] ring = new Grid[xy.length/2];
        for (int i=0; i<ring.length; i++) ring[i]=new Grid(xy[2*i],xy[2*i+1]);
        for (int i=-2; i<=34; i++) {
            for (int j=-2; j<=34; j++) {
                double dx=i*0.25, dy=j*0.25;
                Grid p = new Grid(x+dx,y+dy);
                boolean inside = dx>0 && dx<8 && dy>0 && dy<3+1.25*Math.abs(dx-4);
                double distance = Double.POSITIVE_INFINITY;
                for (int k=1; k<ring.length; k++)
                    distance = Math.min(distance, Planar.segmentDistance(p,ring[k-1],ring[k]));
                for (double tolerance : new double[]{0,0.25,0.5}) {
                    var expected = distance<=tolerance ? Planar.Position.BOUNDARY :
                            inside ? Planar.Position.INSIDE : Planar.Position.OUTSIDE;
                    assertEquals(expected, Planar.locate(p,tolerance,ring));
                    assertEquals(expected, Planar.locate(p.east(),p.north(),tolerance,xy,0,ring.length));
                }
            }
        }
    }

    @Test void lengthIgnoresHeightsAndTreatsBothDatelineRepresentationsAsOnePoint() {
        var route = new Geo[]{new Geo(179,0,5), new Geo(180,0), new Geo(-180,0,30), new Geo(-179,0)};
        double[] xy = {99, 179,0, 180,0, -180,0, -179,0, 77};
        double[] saved = xy.clone();
        assertEquals(222638.981586547, Geodesy.length(WGS84, route), 1e-5);
        assertEquals(Geodesy.length(WGS84, route), Geodesy.length(WGS84, xy, 1, 4), 1e-8);
        assertArrayEquals(saved, xy);
        assertEquals(0, Geodesy.length(WGS84, xy, xy.length, 0));
        assertEquals(0, Geodesy.length(CGCS2000, new double[]{112,90, 115,90}, 0, 2));
        assertThrows(IndexOutOfBoundsException.class, () -> Geodesy.length(WGS84, xy, 1, Integer.MAX_VALUE));
        assertThrows(IllegalArgumentException.class, () -> Geodesy.length(WGS84, new double[]{0,91}, 0, 1));
        assertThrows(ArithmeticException.class, () -> Geodesy.length(WGS84, new double[]{0,0,179.999,0}, 0, 2));
        assertThrows(ArithmeticException.class, () -> Geodesy.length(WGS84, new Geo(0,-90), new Geo(1,90)));
    }
}
