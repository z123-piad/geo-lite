package dev.geolite;

import static java.lang.Math.*;

/** Immutable transverse Mercator, Krüger series through n^6 (Karney 2011). */
public final class Projection {
    // These private tables depend only on the ellipsoid, never on the zone or scale.
    private static final Coefficients[] TERMS = coefficients();
    private final double central, east0, north0, radius;
    private final Coefficients terms;
    public final Ellipsoid ellipsoid;

    public Projection(Ellipsoid ellipsoid, double centralMeridian, double scale,
                      double falseEasting, double falseNorthing) {
        Geo.check(centralMeridian, 0);
        if (!(scale>0) || !Double.isFinite(scale*ellipsoid.a) || !Double.isFinite(falseEasting)
                || !Double.isFinite(falseNorthing)) throw new IllegalArgumentException("Invalid projection parameters");
        this.ellipsoid=ellipsoid;
        central=centralMeridian; east0=falseEasting; north0=falseNorthing;
        terms = TERMS[ellipsoid.ordinal()];
        radius = scale*terms.radius;
    }

    private static Coefficients[] coefficients() {
        Ellipsoid[] values = Ellipsoid.values();
        Coefficients[] tables = new Coefficients[values.length];
        for (Ellipsoid el : values) tables[el.ordinal()] = new Coefficients(el);
        return tables;
    }

    private static final class Coefficients {
        final double radius;
        final double[] alpha, beta, conformal;

        Coefficients(Ellipsoid ellipsoid) {
            double n=ellipsoid.f/(2-ellipsoid.f), n2=n*n, n3=n2*n, n4=n3*n, n5=n4*n, n6=n5*n;
            radius=ellipsoid.a/(1+n)*(1+n2/4+n4/64+n6/256);
            alpha = new double[]{
                n/2-2*n2/3+5*n3/16+41*n4/180-127*n5/288+7891*n6/37800,
                13*n2/48-3*n3/5+557*n4/1440+281*n5/630-1983433*n6/1935360,
                61*n3/240-103*n4/140+15061*n5/26880+167603*n6/181440,
                49561*n4/161280-179*n5/168+6601661*n6/7257600,
                34729*n5/80640-3418889*n6/1995840,212378941*n6/319334400};
            beta = new double[]{
                n/2-2*n2/3+37*n3/96-n4/360-81*n5/512+96199*n6/604800,
                n2/48+n3/15-437*n4/1440+46*n5/105-1118711*n6/3870720,
                17*n3/480-37*n4/840-209*n5/4480+5569*n6/90720,
                4397*n4/161280-11*n5/504-830251*n6/7257600,
                4583*n5/161280-108847*n6/3991680,20648693*n6/638668800};

            // x = e sin(phi), u = e atanh(x). tan(chi)/tan(phi) = cosh(u) - e sinh(u)/x.
            // Differentiate the two series to obtain their coefficients in powers of x².
            conformal = new double[7];
            double c = 1, s = ellipsoid.e2;
            conformal[0] = c - s;
            for (int k = 1; k <= 6; k++) {
                c = (s + (2*k - 2)*c) / (2*k);
                s = (ellipsoid.e2*c + (2*k - 1)*s) / (2*k + 1);
                conformal[k] = c - s;
            }
        }
    }
    public double centralMeridian() { return central; }
    public static Projection gk(Ellipsoid datum,double meridian) {
        return new Projection(datum,meridian,1,500000,0);
    }
    /** Chinese 3° or 6° zone numbering in the eastern hemisphere. */
    public static Projection zone(Ellipsoid datum,int width,int number,boolean prefixed) {
        if ((width!=3 && width!=6) || number<1 || number>180/width)
            throw new IllegalArgumentException("Invalid zone");
        return new Projection(datum,width*number-(width==6?3:0),1,500000+(prefixed?number*1e6:0),0);
    }
    public static int zoneNumber(double lon,int width) {
        if (!(lon>=0 && lon<=180) || (width!=3 && width!=6)) throw new IllegalArgumentException("Invalid zone input");
        if (width==6) return min(30,(int)(lon/6)+1);
        if (lon<1.5) throw new IllegalArgumentException("No positive 3-degree zone");
        // Compare with the exact half-degree boundary before any rounding can move it.
        int west = (int)(lon/3);
        return lon >= west*3 + 1.5 ? west+1 : west;
    }
    public static Projection utm(int zone, boolean south) {
        if(zone<1 || zone>60)throw new IllegalArgumentException("Invalid UTM zone");
        return new Projection(Ellipsoid.WGS84,6*zone-183,0.9996,500000,south?1e7:0);
    }
    /** CGCS2000 6°/3° with or without zone prefix, and WGS84 UTM. */
    public static Projection epsg(int code) {
        if(code>=4491 && code<=4501)return zone(Ellipsoid.CGCS2000,6,code-4478,true);
        if(code>=4502 && code<=4512)return zone(Ellipsoid.CGCS2000,6,code-4489,false);
        if(code>=4513 && code<=4533)return zone(Ellipsoid.CGCS2000,3,code-4488,true);
        if(code>=4534 && code<=4554)return zone(Ellipsoid.CGCS2000,3,code-4509,false);
        if(code>=32601 && code<=32660)return utm(code-32600,false);
        if(code>=32701 && code<=32760)return utm(code-32700,true);
        throw new IllegalArgumentException("Unsupported projected EPSG:"+code);
    }
    public Grid forward(Geo point) {
        double[] pair=new double[2];
        forward(point.lon(),point.lat(),pair,0);
        return new Grid(pair[0],pair[1]);
    }
    public Geo inverse(Grid point) {
        double[] pair=new double[2];
        inverse(point.east(),point.north(),pair,0);
        return new Geo(pair[0],pair[1]);
    }
    private static double atanh(double x) { return 0.5*log1p(2*x/(1-x)); }

    private double conformalRatio(double tau) {
        double t2 = tau*tau;
        double y = ellipsoid.e2*t2/(1+t2);  // x² <= 0.0067 for both ellipsoids
        double[] a = terms.conformal;
        return a[0]+y*(a[1]+y*(a[2]+y*(a[3]+y*(a[4]+y*(a[5]+y*a[6])))));
    }

    // The inverse domain check bounds |2 eta| by 0.44. Tail after x^13 is < 4e-18.
    private static double sinhLocal(double x) {
        double y = x*x;
        return x + x*y*(1.0/6 + y*(1.0/120 + y*(1.0/5040 + y*(1.0/362880
                + y*(1.0/39916800 + y/6227020800.0)))));
    }

    private void series(double xi, double eta, double s, double c, double sh, double ch,
                        double[] coeff, double sign, double[] out, int i) {
        // Complex Clenshaw recurrence with 2 cos(2(xi + i eta)).
        double cr=2*c*ch, ci=-2*s*sh, ar=coeff[5], ai=0, br=0, bi=0;
        for (int j=4; j>=0; j--) {
            double nr=cr*ar-ci*ai-br+coeff[j], ni=ci*ar+cr*ai-bi;
            br=ar; bi=ai; ar=nr; ai=ni;
        }
        xi += sign*(ar*(s*ch) - ai*(c*sh));
        eta += sign*(ai*(s*ch) + ar*(c*sh));
        // Do not use the caller's output as scratch space: the inverse can still fail.
        if (sign < 0) {
            finishInverse(xi, eta, out, i);
        } else {
            double east = east0 + radius*eta, north = north0 + radius*xi;
            if (!Double.isFinite(east) || !Double.isFinite(north))
                throw new IllegalArgumentException("Invalid projected point");
            out[i] = east;
            out[i+1] = north;
        }
    }
    public void forward(double lon,double lat,double[] out,int i) {
        java.util.Objects.checkFromIndexSize(i, 2, out.length);
        forwardPoint(lon,lat,out,i);
    }
    private void forwardPoint(double lon,double lat,double[] out,int i) {
        Geo.check(lon,lat);
        double dl=Geo.wrap(lon-central);
        if(abs(dl)>12 || abs(lat)==90)throw new IllegalArgumentException("Outside local projection domain");
        double phi=toRadians(lat), lambda=toRadians(dl);
        double tau = tan(phi), t = tau * conformalRatio(tau);
        double sl = sin(lambda), cl = cos(lambda);
        // tan(xi) = t/cl and tanh(eta) = sl/u. Reuse their common denominator.
        double u = sqrt(1+t*t), inv = 1/(cl*cl+t*t);
        series(atan2(t,cl), atanh(sl/u), 2*t*cl*inv, (cl*cl-t*t)*inv,
                2*sl*u*inv, 1+2*sl*sl*inv, terms.alpha, 1, out, i);
    }
    public void inverse(double east,double north,double[] out,int i) {
        java.util.Objects.checkFromIndexSize(i, 2, out.length);
        inversePoint(east,north,out,i);
    }
    private void inversePoint(double east,double north,double[] out,int i) {
        double eta=(east-east0)/radius,xi=(north-north0)/radius;
        if(!(abs(eta)<0.22 && abs(xi)<PI/2))throw new IllegalArgumentException("Invalid projected point or zone prefix");
        double sh = sinhLocal(2*eta);
        series(xi, eta, sin(2*xi), cos(2*xi), sh, sqrt(1+sh*sh), terms.beta, -1, out, i);
    }
    private void finishInverse(double xi,double eta,double[] out,int i) {
        double sh=sinhLocal(eta), c=cos(xi);
        double dl=toDegrees(atan2(sh,c));
        if(abs(dl)>12.000000001)throw new IllegalArgumentException("Wrong central meridian or zone");
        double t=sin(xi)/sqrt(sh*sh+c*c);
        // The relative correction contracts by < 4e-6 on WGS84 and CGCS2000.
        double tau = t / terms.conformal[0];
        tau = t / conformalRatio(tau);
        tau = t / conformalRatio(tau);
        out[i]=Geo.wrap(central+dl);out[i+1]=toDegrees(atan(tau));
    }
    /**
     * Convert interleaved lon/lat (degrees) to east/north (metres), or the reverse.
     * Offset counts array elements, count counts points. On failure the zero-based
     * point index is relative to the slice. Only preceding points are changed.
     */
    public void transform(double[] xy,int offset,int count,boolean inverse) {
        int end = Batch.end(xy, offset, count, 2), i = offset;
        try {
            for (; i < end; i += 2) {
                if (inverse) inversePoint(xy[i], xy[i+1], xy, i);
                else forwardPoint(xy[i], xy[i+1], xy, i);
            }
        } catch (IllegalArgumentException ex) {
            throw Batch.failure((i - offset) / 2, ex);
        }
    }
}
