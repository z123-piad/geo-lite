package dev.geolite;

import static java.lang.Math.*;

/** Immutable transverse Mercator, Krüger series through n^6 (Karney 2011). */
public final class Projection {
    private final double central, east0, north0, radius, e;
    private final double[] alpha, beta;
    public final Ellipsoid ellipsoid;

    public Projection(Ellipsoid ellipsoid, double centralMeridian, double scale,
                      double falseEasting, double falseNorthing) {
        Geo.check(centralMeridian, 0);
        if (!(scale>0) || !Double.isFinite(scale*ellipsoid.a) || !Double.isFinite(falseEasting)
                || !Double.isFinite(falseNorthing)) throw new IllegalArgumentException("Invalid projection parameters");
        this.ellipsoid=ellipsoid;
        central=centralMeridian; east0=falseEasting; north0=falseNorthing;
        e=sqrt(ellipsoid.e2);
        double n=ellipsoid.f/(2-ellipsoid.f), n2=n*n, n3=n2*n, n4=n3*n, n5=n4*n, n6=n5*n;
        radius=scale*ellipsoid.a/(1+n)*(1+n2/4+n4/64+n6/256);
        alpha=new double[]{
            n/2-2*n2/3+5*n3/16+41*n4/180-127*n5/288+7891*n6/37800,
            13*n2/48-3*n3/5+557*n4/1440+281*n5/630-1983433*n6/1935360,
            61*n3/240-103*n4/140+15061*n5/26880+167603*n6/181440,
            49561*n4/161280-179*n5/168+6601661*n6/7257600,
            34729*n5/80640-3418889*n6/1995840,212378941*n6/319334400};
        beta=new double[]{
            n/2-2*n2/3+37*n3/96-n4/360-81*n5/512+96199*n6/604800,
            n2/48+n3/15-437*n4/1440+46*n5/105-1118711*n6/3870720,
            17*n3/480-37*n4/840-209*n5/4480+5569*n6/90720,
            4397*n4/161280-11*n5/504-830251*n6/7257600,
            4583*n5/161280-108847*n6/3991680,20648693*n6/638668800};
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
        int number=width==6 ? min(30,(int)(lon/6)+1) : (int)floor(lon/3+0.5);
        if(number==0) throw new IllegalArgumentException("No positive 3-degree zone");
        return number;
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
    private static void series(double xi,double eta,double[] coeff,double sign,double[] out,int i) {
        // sin(2j*z) recurrence avoids six pairs of transcendentals per point.
        double s=sin(2*xi), c=cos(2*xi), sh=sinh(2*eta), ch=cosh(2*eta);
        double re=s*ch, im=c*sh, cr=2*c*ch, ci=-2*s*sh, pr=0, pi=0;
        for(double a:coeff) {
            xi+=sign*a*re; eta+=sign*a*im;
            double nr=cr*re-ci*im-pr, ni=ci*re+cr*im-pi;
            pr=re;pi=im;re=nr;im=ni;
        }
        out[i]=eta;out[i+1]=xi;
    }
    public void forward(double lon,double lat,double[] out,int i) {
        Geo.check(lon,lat);
        double dl=Geo.wrap(lon-central);
        if(abs(dl)>12 || abs(lat)==90)throw new IllegalArgumentException("Outside local projection domain");
        double phi=toRadians(lat), lambda=toRadians(dl);
        double tau=tan(phi), sigma=sinh(e*atanh(e*sin(phi)));
        double t=tau*sqrt(1+sigma*sigma)-sigma*sqrt(1+tau*tau);
        series(atan2(t,cos(lambda)),atanh(sin(lambda)/sqrt(1+t*t)),alpha,1,out,i);
        out[i]=east0+radius*out[i];out[i+1]=north0+radius*out[i+1];
    }
    public void inverse(double east,double north,double[] out,int i) {
        double eta=(east-east0)/radius,xi=(north-north0)/radius;
        if(!(abs(eta)<0.22 && abs(xi)<PI/2))throw new IllegalArgumentException("Invalid projected point or zone prefix");
        series(xi,eta,beta,-1,out,i);
        double sh=sinh(out[i]), c=cos(out[i+1]);
        double dl=toDegrees(atan2(sh,c));
        if(abs(dl)>12.000000001)throw new IllegalArgumentException("Wrong central meridian or zone");
        double t=sin(out[i+1])/sqrt(sh*sh+c*c);
        double tau=t/(1-ellipsoid.e2);
        for(int j=0;j<5;j++) {
            double q=sqrt(1+tau*tau), sigma=sinh(e*atanh(e*tau/q));
            double tp=tau*sqrt(1+sigma*sigma)-sigma*q;
            double dt=(t-tp)*(1+(1-ellipsoid.e2)*tau*tau)/((1-ellipsoid.e2)*q*sqrt(1+tp*tp));
            tau+=dt;
            if(abs(dt)<1e-15*max(1,abs(tau)))break;
        }
        out[i]=Geo.wrap(central+dl);out[i+1]=toDegrees(atan(tau));
    }
    /** In-place pairs. Validate range before processing. Invalid coordinates can leave earlier pairs converted. */
    public void transform(double[] xy,int offset,int count,boolean inverse) {
        if(count<0 || offset<0 || offset>xy.length || count>(xy.length-offset)/2)
            throw new IndexOutOfBoundsException();
        for(int i=offset,end=offset+2*count;i<end;i+=2){
            if(inverse)inverse(xy[i],xy[i+1],xy,i);else forward(xy[i],xy[i+1],xy,i);
        }
    }
}
