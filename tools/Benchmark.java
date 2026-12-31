import dev.geolite.*;
import java.lang.management.ManagementFactory;
import java.util.Arrays;
import java.util.Locale;

/** Single-thread smoke benchmark. Run after packaging. No dependency on benchmark frameworks. */
public class Benchmark {
    static final int N=100000;
    static final double[] input=new double[2*N], projected=new double[2*N], work=new double[2*N];
    static final Projection P=Projection.epsg(4547);
    static volatile double sink;
    static final com.sun.management.ThreadMXBean MX=(com.sun.management.ThreadMXBean)ManagementFactory.getThreadMXBean();
    static void run(boolean inverse) {
        double[] time=new double[9];long bytes=0;
        for(int i=-12;i<time.length;i++) {
            System.arraycopy(inverse?projected:input,0,work,0,work.length);
            long before=MX.getCurrentThreadAllocatedBytes();long start=System.nanoTime();
            P.transform(work,0,N,inverse);
            long elapsed=System.nanoTime()-start, allocated=MX.getCurrentThreadAllocatedBytes()-before;
            double checksum=0;
            for(double v:work)checksum+=v;
            sink=checksum;
            if(i>=0){time[i]=elapsed/(double)N;bytes+=allocated;}
        }
        Arrays.sort(time);
        System.out.printf(Locale.ROOT,"%s %.1f ns/point, %.0f points/s, %d bytes allocated in %d points%n",
                inverse?"inverse":"forward",time[4],1e9/time[4],bytes,N*time.length);
    }
    public static void main(String[] args) {
        if(!MX.isThreadAllocatedMemorySupported())throw new UnsupportedOperationException();
        MX.setThreadAllocatedMemoryEnabled(true);
        for(int i=0;i<N;i++){input[2*i]=115.5+3.0*(i%997)/997;input[2*i+1]=18+36.0*(i%991)/991;}
        System.arraycopy(input,0,projected,0,input.length);
        P.transform(projected,0,N,false);
        run(false);run(true);
    }
}
