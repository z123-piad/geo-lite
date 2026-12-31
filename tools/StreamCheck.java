import dev.geolite.*;
import java.util.Locale;
import static dev.geolite.Ellipsoid.*;

/** End-to-end small-heap check. The timed loop includes data generation and verification. */
public class StreamCheck {
    private static final Projection P = Projection.epsg(4547);
    private static final Helmert H = new Helmert(1, 2, -3, 0.1, -0.3, 0.6, 1.2);
    private static final int BLOCK = 4096;
    private static double lon(int i) { return 112.5 + 3.0*(i%997)/997; }
    private static double lat(int i) { return 18 + 36.0*(i%991)/991; }
    private static double height(int i) { return i%9500 - 500; }

    private enum Mode { PROJECTION, ECEF, HELMERT }

    private static void process(Mode mode, int total, int stride, int block, double[] data, double[] errors) {
        double degrees = 0, metres = 0;
        for (int base=0; base<total;) {
            int count = Math.min(block,total-base);
            for (int i=0, j=0; i<count; i++, j+=stride) {
                data[j] = lon(base+i);
                data[j+1] = lat(base+i);
                if (stride == 3) data[j+2] = height(base+i);
            }
            switch (mode) {
                case PROJECTION -> {
                    P.transform(data, 0, count, false);
                    P.transform(data, 0, count, true);
                }
                case ECEF -> {
                    WGS84.toEcef(data, 0, count);
                    WGS84.fromEcef(data, 0, count);
                }
                case HELMERT -> {
                    H.transform(data, 0, count, WGS84, CGCS2000);
                    H.reverse(data, 0, count, WGS84, CGCS2000);
                }
            }
            for (int i=0,j=0; i<count; i++,j+=stride) {
                degrees = Math.max(degrees, Math.abs(data[j]-lon(base+i)));
                degrees = Math.max(degrees, Math.abs(data[j+1]-lat(base+i)));
                if (stride == 3) metres = Math.max(metres, Math.abs(data[j+2]-height(base+i)));
            }
            base += count;
        }
        errors[0] = degrees;
        errors[1] = metres;
    }

    public static void main(String[] args) {
        Mode mode = args.length == 0 ? Mode.PROJECTION : Mode.valueOf(args[0].toUpperCase(Locale.ROOT));
        int total = args.length < 2 ? 10_000_000 : Integer.parseInt(args[1]);
        if (total <= 0) throw new IllegalArgumentException("Point count must be positive");
        int stride = mode == Mode.PROJECTION ? 2 : 3;
        double[] data = new double[stride*BLOCK], errors = new double[2];
        // Warm both per-call slice checks and per-point arithmetic on tiered JVMs.
        for (int pass=0; pass<4; pass++) measure(mode, 262144, stride, 64, data, errors, false);
        measure(mode, 262144, stride, BLOCK, data, errors, false);
        measure(mode, total, stride, BLOCK, data, errors, true);
    }

    private static void measure(Mode mode, int total, int stride, int block, double[] data, double[] errors, boolean report) {
        long gc = Benchmark.gcCount();
        long before = Benchmark.allocated(), start = System.nanoTime();
        process(mode, total, stride, block, data, errors);
        long duration = System.nanoTime()-start, after = Benchmark.allocated();
        long collections = Benchmark.gcCount() - gc;
        if (!report) return;
        boolean measured = before >= 0 && after >= before;
        System.out.printf(Locale.ROOT,
                "JDK %s %s n=%d heap=%d buffer=%d ns/roundtrip=%.2f bytes=%s GC=%d deg=%.4g m=%.4g%n",
                Runtime.version(), mode, total, Runtime.getRuntime().maxMemory(), data.length*8,
                duration/(double)total, measured ? Long.toString(after-before) : "n/a", collections, errors[0], errors[1]);
        if (!(errors[0] < 1e-10 && errors[1] < 1e-6)) throw new AssertionError("Round trip failed");
        if (measured && after != before) throw new AssertionError("Unexpected allocation in timed loop");
    }
}
