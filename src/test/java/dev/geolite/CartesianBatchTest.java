package dev.geolite;

import org.junit.jupiter.api.Test;
import static dev.geolite.Ellipsoid.*;
import static org.junit.jupiter.api.Assertions.*;

class CartesianBatchTest {
    private final Helmert h = new Helmert(1, 2, -3, 0.1, -0.3, 0.6, 1.2);

    @Test void ecefHelmertMatchesProjPositionVectorInBothDirections() {
        double[] xyz = {7, 3657660.66,255768.55,5201382.11, -2700001,4100000,-3987123.4, 8};
        // PROJ 9.8.1: helmert, convention=position_vector, parameters as above.
        double[] expected = {7, 3657657.7400786453,255778.9749343669,5201390.795516944,
                -2700009.3673891905,4100000.999020325,-3987133.123806586, 8};
        var data = xyz.clone();
        h.apply(data, 1, 2);
        assertArrayEquals(expected, data, 1e-8);
        h.undo(expected, 1, 2);
        assertArrayEquals(xyz, expected, 1e-8);
    }

    @Test void geodeticHelmertMatchesProjWithReversedEllipsoidOrderOnReturn() {
        double[] geo = {7, 116,40,58.3, -80.7,-33.8,-10, 8};
        // PROJ: cart WGS84 -> helmert position_vector -> inverse cart GRS80.
        double[] expected = {7, 116.000218451181,39.99995962937717,65.051922429353,
                -80.69976151578854,-33.80004533226559,-2.1862444831058383, 8};
        var data = geo.clone();
        h.transform(data, 1, 2, WGS84, CGCS2000);
        assertGeodetic(expected, data);
        h.reverse(expected, 1, 2, WGS84, CGCS2000);
        assertGeodetic(geo, expected);
    }

    private static void assertGeodetic(double[] expected, double[] actual) {
        for (int i = 0; i < expected.length; i++)
            assertEquals(expected[i], actual[i], i % 3 == 0 ? 1e-6 : 1e-10);
    }

    @Test void finalStageFailureRestoresOriginalGeodeticTriple() {
        var shift = new Helmert(-WGS84.a,0,0,0,0,0,0);
        double[] data = {-7, 90,0,0, 0,0,123, 50,50,50, 8};
        var ex = assertThrows(IllegalArgumentException.class,
                () -> shift.transform(data, 1, 3, WGS84, CGCS2000));
        assertTrue(ex.getMessage().contains("point 1"));
        assertEquals(-7, data[0]);
        assertEquals(135, data[1], 1e-10);
        assertArrayEquals(new double[]{0,0,123,50,50,50,8}, java.util.Arrays.copyOfRange(data, 4, 11));
        double[] invalid = {1,2,Double.NaN, 4,5,6};
        var saved = invalid.clone();
        assertThrows(IllegalArgumentException.class, () -> h.undo(invalid, 0, 2));
        assertThrows(IndexOutOfBoundsException.class, () -> h.apply(invalid, 2, Integer.MAX_VALUE));
        assertArrayEquals(saved, invalid);
    }

    @Test void overflowAndInvalidRangesCannotLeaveMixedUnits() {
        double[] input = {9, 0,0,20, 0,0,1e308, 110,36,90, 8};
        var data = input.clone();
        var scale = new Helmert(0,0,0,0,0,0,1e6);
        var ex = assertThrows(IllegalArgumentException.class,
                () -> scale.transform(data, 1, 3, WGS84, WGS84));
        assertTrue(ex.getMessage().contains("point 1"));
        assertEquals(WGS84.a+40, data[3], 1e-6);
        assertArrayEquals(java.util.Arrays.copyOfRange(input,4,11), java.util.Arrays.copyOfRange(data,4,11));
        var reverse = new Helmert(WGS84.a,0,0,0,0,0,0);
        assertThrows(IllegalArgumentException.class, () -> reverse.reverse(input,1,1,WGS84,CGCS2000));
        assertThrows(IndexOutOfBoundsException.class, () -> h.transform(input,1,4,WGS84,CGCS2000));
        assertThrows(NullPointerException.class, () -> h.reverse(input,1,1,null,CGCS2000));
        assertArrayEquals(new double[]{9, 0,0,20, 0,0,1e308, 110,36,90, 8}, input);
    }

    @Test void repeatedChunkConversionUsesSameEllipsoidOrderAsScalarCalls() {
        double[] values = {178.5,50,5, -12,48,21, -2,-87,-300};
        var data = values.clone();
        h.transform(data, 0, 2, CGCS2000, WGS84);
        h.transform(data, 6, 1, CGCS2000, WGS84);
        for (int i=0; i<data.length; i+=3) {
            var expected = h.transform(new Geo(values[i],values[i+1],values[i+2]),CGCS2000,WGS84);
            assertEquals(expected, new Geo(data[i],data[i+1],data[i+2]));
        }
        h.reverse(data,0,3,CGCS2000,WGS84);
        for (int i=0; i<data.length; i++) assertEquals(values[i],data[i],i%3==2 ? 1e-6 : 1e-10);
    }

    @Test void convertOnlyTheRequestedTriplesIncludingAxisPoints() {
        double[] geo = {-1, 0,0,10, 90,0,-20, 9};
        double[] xyz = {-1, WGS84.a+10,0,0, 0,WGS84.a-20,0, 9};
        var data = geo.clone();
        WGS84.toEcef(data, 1, 2);
        assertArrayEquals(xyz, data, 1e-8);
        WGS84.fromEcef(data, 1, 2);
        assertArrayEquals(geo, data, 1e-8);

        data = new double[]{0,0,CGCS2000.b+50, 0,0,-CGCS2000.b};
        CGCS2000.fromEcef(data, 0, 2);
        assertArrayEquals(new double[]{0,90,50, 0,-90,0}, data, 1e-8);
    }

    @Test void invalidSliceNeverModifiesCoordinates() {
        double[] input = {0,0,0, 1,2,3};
        var data = input.clone();
        WGS84.fromEcef(data, data.length, 0);
        assertThrows(IndexOutOfBoundsException.class, () -> WGS84.toEcef(data, 1, 2));
        assertThrows(IndexOutOfBoundsException.class, () -> CGCS2000.fromEcef(data, 0, Integer.MAX_VALUE));
        assertArrayEquals(input, data);
    }

    @Test void orbitalHeightsPolesAndInteriorErrors() {
        for (Ellipsoid el : Ellipsoid.values()) {
            double[] data = {179.999,89.9999999,-11000, -12,-45,35786000, -180,0,100000000};
            double[] original = data.clone();
            el.toEcef(data, 0, 3);
            el.fromEcef(data, 0, 3);
            for (int i = 0; i < data.length; i++)
                assertEquals(original[i], data[i], i%3 == 2 ? 1e-6 : 1e-10);
            double[] interior = {100000,0,20000};
            var err = assertThrows(ArithmeticException.class, () -> el.fromEcef(interior, 0, 1));
            assertTrue(err.getMessage().contains("point 0"));
            assertArrayEquals(new double[]{100000,0,20000}, interior);
        }
    }

    @Test void invalidGeodeticAndCartesianCoordinatesLeaveTheSuffixIntact() {
        for (double[] bad : new double[][]{{181,2,3}, {0,-91,0}, {0,0,Double.NaN}}) {
            double[] data = {17, 0,0,0, bad[0],bad[1],bad[2], 3,2,1};
            var ex = assertThrows(IllegalArgumentException.class, () -> WGS84.toEcef(data, 1, 3));
            assertTrue(ex.getMessage().contains("point 1"));
            assertArrayEquals(new double[]{17, WGS84.a,0,0, bad[0],bad[1],bad[2], 3,2,1}, data);
        }
        for (double invalid : new double[]{0, Double.POSITIVE_INFINITY, Double.NaN}) {
            double[] data = {WGS84.a,0,0, 0,0,invalid, WGS84.a,0,0};
            var ex = assertThrows(IllegalArgumentException.class, () -> WGS84.fromEcef(data, 0, 3));
            assertTrue(ex.getMessage().contains("point 1"));
            assertArrayEquals(new double[]{0,0,0, 0,0,invalid, WGS84.a,0,0}, data, 1e-8);
        }
    }
}
