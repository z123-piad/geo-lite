package dev.geolite;

import org.junit.jupiter.api.Test;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.ArrayList;
import static org.junit.jupiter.api.Assertions.*;

class ProjectionBatchTest {
    private final Projection projection = Projection.epsg(4547);

    @Test void epsgCodesAndZoneEdgesAreUnambiguous() {
        assertEquals(new Grid(500000, 0), projection.forward(new Geo(114, 0, 100)));
        assertEquals(new Grid(38500000, 0), Projection.epsg(4526).forward(new Geo(114, 0)));
        assertEquals(new Grid(500000, 10000000), Projection.epsg(32760).forward(new Geo(177, 0)));
        assertThrows(IllegalArgumentException.class, () -> Projection.epsg(32661));
        assertThrows(IllegalArgumentException.class, () -> Projection.zoneNumber(1.49, 3));
        assertEquals(1, Projection.zoneNumber(1.5, 3));
        assertEquals(60, Projection.zoneNumber(180, 3));
        assertEquals(30, Projection.zoneNumber(180, 6));
    }

    @Test void oneRepresentableStepAcrossEveryZoneBoundary() {
        assertThrows(IllegalArgumentException.class, () -> Projection.zoneNumber(Math.nextDown(1.5), 3));
        for (int width : new int[]{3,6}) {
            for (int eastZone=2; eastZone<=180/width; eastZone++) {
                double boundary=width*(eastZone-1)+(width==3 ? 1.5 : 0);
                assertEquals(eastZone-1, Projection.zoneNumber(Math.nextDown(boundary), width));
                assertEquals(eastZone, Projection.zoneNumber(boundary, width));
                assertEquals(eastZone, Projection.zoneNumber(Math.nextUp(boundary), width));
            }
        }
    }

    @Test void validateEntireSliceBeforeWriting() {
        double[] original = {114, 0, 115, 30};
        double[] xy = original.clone();
        for (int[] slice : new int[][]{{-1,1}, {0,-1}, {1,2}, {5,0}, {0,Integer.MAX_VALUE}}) {
            assertThrows(IndexOutOfBoundsException.class,
                    () -> projection.transform(xy, slice[0], slice[1], false));
        }
        projection.transform(xy, xy.length, 0, true);
        assertArrayEquals(original, xy);
    }

    @Test void invalidPointsKeepTheirOriginalValuesAtAnyIndex() {
        for (boolean inverse : new boolean[]{false, true}) {
            for (int index = 0; index < 3; index++) {
                double[] xy = inverse ? new double[]{500000,0,500000,0,500000,0}
                                      : new double[]{114,0,114,0,114,0};
                xy[2*index+1] = index == 0 ? Double.NaN : Double.POSITIVE_INFINITY;
                double[] expected = xy.clone();
                for (int i = 0; i < index; i++) expected[2*i] = inverse ? 114 : 500000;
                var ex = assertThrows(IllegalArgumentException.class, () -> projection.transform(xy, 0, 3, inverse));
                assertTrue(ex.getMessage().contains("point " + index));
                assertArrayEquals(expected, xy);
            }
        }
    }

    @Test void sameProjectionIsSafeWithIndependentChunks() throws Exception {
        var workers = Executors.newFixedThreadPool(4);
        try {
            var tasks = new ArrayList<Future<?>>();
            for (int job = 0; job < 12; job++) {
                int lat = job * 15 - 82;
                tasks.add(workers.submit(() -> {
                    double[] xy = {7,102,lat,114,lat,126,lat,9};
                    double[] original = xy.clone();
                    for (int start = 0; start < 3; start += 2) {
                        int count = Math.min(2, 3 - start);
                        projection.transform(xy, 1+2*start, count, false);
                        projection.transform(xy, 1+2*start, count, true);
                    }
                    assertArrayEquals(original, xy, 1e-10);
                }));
            }
            for (var task : tasks) task.get();
        } finally {
            workers.shutdownNow();
        }
    }

    @Test void singlePointDoesNotPartiallyWriteOnFailure() {
        double[] out = {5, 6, 7};
        assertThrows(IllegalArgumentException.class, () -> projection.inverse(1880000, 0, out, 1));
        assertArrayEquals(new double[]{5, 6, 7}, out);
        assertThrows(IndexOutOfBoundsException.class, () -> projection.forward(114, 0, out, 2));
        assertThrows(IndexOutOfBoundsException.class, () -> projection.inverse(500000, 0, out, 2));
        assertArrayEquals(new double[]{5, 6, 7}, out);
    }

    @Test void projectionRejectsOutOfDomainAndOverflowBeforeWriting() {
        double[] xy = {114,0, 126.001,0, 114,90};
        assertThrows(IllegalArgumentException.class, () -> projection.transform(xy,0,3,false));
        assertThrows(IllegalArgumentException.class, () -> projection.transform(xy,4,1,false));
        assertArrayEquals(new double[]{500000,0, 126.001,0, 114,90}, xy);
        var extreme = new Projection(Ellipsoid.WGS84, 0, 1e301, 0, Double.MAX_VALUE);
        assertThrows(IllegalArgumentException.class, () -> extreme.forward(0,45,xy,1));
        assertArrayEquals(new double[]{500000,0, 126.001,0, 114,90}, xy);
    }

    @Test void failedInverseKeepsTheBadPointAndSuffixForRetry() {
        double[] xy = {-7, 500000, 0, 1880000, 0, 500000, 0, 9};
        var ex = assertThrows(IllegalArgumentException.class, () -> projection.transform(xy, 1, 3, true));
        assertArrayEquals(new double[]{-7, 114, 0, 1880000, 0, 500000, 0, 9}, xy);
        assertTrue(ex.getMessage().contains("point 1"), ex::getMessage);
        xy[3] = 500000;
        projection.transform(xy, 3, 2, true);
        assertArrayEquals(new double[]{-7, 114, 0, 114, 0, 114, 0, 9}, xy);
    }
}
