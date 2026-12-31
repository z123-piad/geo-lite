import dev.geolite.*;
import java.lang.management.ManagementFactory;
import java.util.Arrays;
import java.util.Locale;
import static dev.geolite.Ellipsoid.*;

/** Single-thread comparison. No benchmark classes are shipped in the library. */
public class Benchmark {
    private static final int WARMUP = 12, SAMPLES = 9;
    private static final Projection P = Projection.epsg(4547);
    private static final Helmert H = new Helmert(1, 2, -3, 0.1, -0.3, 0.6, 1.2);
    private static final com.sun.management.ThreadMXBean MX = allocationCounter();
    private static volatile double sink;

    private static com.sun.management.ThreadMXBean allocationCounter() {
        if (ManagementFactory.getThreadMXBean() instanceof com.sun.management.ThreadMXBean mx
                && mx.isThreadAllocatedMemorySupported()) {
            if (!mx.isThreadAllocatedMemoryEnabled()) mx.setThreadAllocatedMemoryEnabled(true);
            if (mx.isThreadAllocatedMemoryEnabled()) return mx;
        }
        return null;
    }

    static long allocated() {
        return MX == null ? -1 : MX.getCurrentThreadAllocatedBytes();
    }

    private static void measure(String label, int n, Runnable reset, Runnable task,
                                java.util.function.DoubleSupplier checksum) {
        double[] times = new double[SAMPLES];
        long bytes = 0;
        boolean measured = true;
        long gc = 0;
        for (int trial = -WARMUP; trial < SAMPLES; trial++) {
            if (trial == 0) gc = gcCount();
            reset.run();
            long before = allocated(), start = System.nanoTime();
            task.run();
            long duration = System.nanoTime() - start, after = allocated();
            sink = checksum.getAsDouble();
            if (!Double.isFinite(sink)) throw new AssertionError(label);
            if (trial >= 0) {
                times[trial] = duration / (double)n;
                if (before < 0 || after < before) measured = false;
                else bytes += after - before;
            }
        }
        long collections = gcCount() - gc;
        String raw = Arrays.toString(times);
        Arrays.sort(times);
        double median = times[SAMPLES/2];
        System.out.printf(Locale.ROOT, "%s n=%d ns/point=%.2f points/s=%.0f B/point=%s bytes=%s GC=%d sum=%.12g%n",
                label, n, median, 1e9/median,
                measured ? String.format(Locale.ROOT, "%.5f", bytes / ((double)SAMPLES*n)) : "n/a",
                measured ? Long.toString(bytes) : "n/a",
                collections, sink);
        if (Boolean.getBoolean("raw")) System.out.println("  ns/point " + raw);
    }

    static long gcCount() {
        long count = 0;
        for (var gc : ManagementFactory.getGarbageCollectorMXBeans())
            count += Math.max(0, gc.getCollectionCount());
        return count;
    }

    private static double checksum(double[] work) {
        double total = 0;
        for (double v : work) total += v;
        return total;
    }

    private static void projection(int n, String dataset) {
        Projection p = switch (dataset) {
            case "legacy", "zone", "edges" -> P;
            case "north" -> Projection.utm(60, false);
            case "south" -> Projection.utm(1, true);
            default -> throw new IllegalArgumentException("Unknown dataset " + dataset);
        };
        // Repeat small chunks so the timer measures many calls, each on fresh inputs.
        int total = Math.max(1, 100000 / n) * n;
        double[] input = new double[2*total], work = new double[2*total];
        for (int i=0; i<total; i++) {
            double u = (i%997)/997.0, v = (i%991)/991.0;
            input[2*i] = switch (dataset) {
                case "legacy" -> 115.5 + 3.0*(i%997)/997;
                case "edges" -> 114 + (i%2 == 0 ? -1 : 1)*(12 - u*0.01);
                case "zone" -> 112.5 + 3*u;
                default -> p.centralMeridian() - 3 + 6*u;
            };
            input[2*i+1] = switch (dataset) {
                case "north" -> 84*v;
                case "south" -> -80*v;
                case "edges" -> 168*v - 84;
                default -> 18 + 36.0*(i%991)/991;
            };
        }
        Runnable reset = () -> System.arraycopy(input, 0, work, 0, input.length);
        for (boolean inverse : new boolean[]{false, true}) {
            if (inverse) p.transform(input, 0, total, false);
            measure(dataset + "/" + n + (inverse ? "/inverse" : "/forward"), total, reset, () -> {
                for (int i=0; i<work.length; i+=2*n) p.transform(work, i, n, inverse);
            }, () -> checksum(work));
        }
    }

    private static void objects() {
        int n = 4096;
        Geo[] input = new Geo[n];
        Grid[] result = new Grid[n];
        for (int i=0; i<n; i++)
            input[i] = new Geo(112.5+3.0*(i%997)/997, 18+36.0*(i%991)/991);
        for (boolean create : new boolean[]{true, false}) {
            measure(create ? "objects/new" : "objects/reuse", n, () -> {}, () -> {
                for (int i=0; i<n; i++) result[i] = (create ? Projection.epsg(4547) : P).forward(input[i]);
            }, () -> {
                double sum = 0;
                for (Grid g : result) sum += g.east() + g.north();
                return sum;
            });
        }
    }

    private static void cartesian(int n) {
        double[] geo = new double[3*n], work = new double[3*n];
        for (int i=0; i<n; i++) {
            geo[3*i] = -180+360.0*(i%997)/997;
            geo[3*i+1] = -89+178.0*(i%991)/991;
            geo[3*i+2] = i%9500-500;
        }
        double[] xyz = geo.clone();
        WGS84.toEcef(xyz, 0, n);
        Runnable resetGeo = () -> System.arraycopy(geo, 0, work, 0, work.length);
        Runnable resetXyz = () -> System.arraycopy(xyz, 0, work, 0, work.length);
        java.util.function.DoubleSupplier check = () -> checksum(work);
        measure("toEcef", n, resetGeo, () -> WGS84.toEcef(work, 0, n), check);
        measure("fromEcef", n, resetXyz, () -> WGS84.fromEcef(work, 0, n), check);
        measure("apply", n, resetXyz, () -> H.apply(work, 0, n), check);
        measure("undo", n, resetXyz, () -> H.undo(work, 0, n), check);
        measure("three-passes", n, resetGeo, () -> {
            WGS84.toEcef(work, 0, n);
            H.apply(work, 0, n);
            CGCS2000.fromEcef(work, 0, n);
        }, check);
        double[] reference = work.clone();
        measure("transform", n, resetGeo, () -> H.transform(work, 0, n, WGS84, CGCS2000), check);
        if (!Arrays.equals(reference, work)) throw new AssertionError("Inconsistent datum shift");
        measure("reverse", n, () -> System.arraycopy(reference, 0, work, 0, work.length),
                () -> H.reverse(work, 0, n, WGS84, CGCS2000), check);
    }

    private static void paths() {
        int n = 4096;
        Geo[] route = new Geo[n];
        Grid[] ring = new Grid[n];
        double[] geo = new double[2*n], xy = new double[2*n];
        for (int i=0; i<n; i++) {
            double t = 2*Math.PI*i/n, x = Math.sin(t), y = Math.cos(t);
            geo[2*i] = 114 + x*0.1;
            geo[2*i+1] = 30 + y*0.1;
            route[i] = new Geo(geo[2*i], geo[2*i+1]);
            xy[2*i] = 39500000 + 1000*x;
            xy[2*i+1] = 4000000 + 1000*y;
            ring[i] = new Grid(xy[2*i], xy[2*i+1]);
        }
        Grid center = new Grid(39500000,4000000);
        path("length/objects", n, 8, () -> Geodesy.length(WGS84,route));
        path("length/array", n, 8, () -> Geodesy.length(WGS84,geo,0,n));
        path("locate/objects", n, 1024, () -> Planar.locate(center,0.001,ring).ordinal());
        path("locate/array", n, 1024, () -> Planar.locate(center.east(),center.north(),0.001,xy,0,n).ordinal());
        path("area/array", n, 1024, () -> Planar.area(xy,0,n));
        path("perimeter/array", n, 1024, () -> Planar.perimeter(xy,0,n));
    }

    private static void path(String name, int n, int repeats, java.util.function.DoubleSupplier op) {
        measure(name, n*repeats, () -> {}, () -> {
            double sum=0;
            for (int j=0; j<repeats; j++) sum+=op.getAsDouble();
            sink = sum;
        }, () -> sink);
    }

    public static void main(String[] args) {
        System.out.printf("JDK %s %s %s heap=%d warmup=%d samples=%d%n", Runtime.version(),
                System.getProperty("os.name"), System.getProperty("os.arch"),
                Runtime.getRuntime().maxMemory(), WARMUP, SAMPLES);
        int n = args.length < 2 ? 100000 : Integer.parseInt(args[1]);
        if (n <= 0 || n > 1000000) throw new IllegalArgumentException("Expected 1..1000000 points");
        switch (args.length == 0 ? "projection" : args[0]) {
            case "projection" -> projection(n, args.length < 3 ? "legacy" : args[2]);
            case "matrix" -> {
                for (int size : new int[]{1, 256, 4096, 100000})
                    for (String d : new String[]{"zone","edges","north","south"}) projection(size, d);
            }
            case "objects" -> objects();
            case "cartesian" -> cartesian(n);
            case "paths" -> paths();
            default -> throw new IllegalArgumentException("Expected projection, matrix, objects, cartesian or paths");
        }
    }
}
