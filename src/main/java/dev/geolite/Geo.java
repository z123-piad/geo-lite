package dev.geolite;

/** 经度、纬度（十进制度），椭球高（米）。 */
public record Geo(double lon, double lat, double height) {
    public Geo(double lon, double lat) { this(lon, lat, 0); }
    public Geo {
        check(lon, lat, height);
    }
    static void check(double lon, double lat, double height) {
        check(lon, lat);
        if (!Double.isFinite(height)) throw new IllegalArgumentException("Invalid height");
    }
    static void check(double lon, double lat) {
        if (!(Math.abs(lon) <= 180 && Math.abs(lat) <= 90))
            throw new IllegalArgumentException("Expected longitude [-180,180], latitude [-90,90]");
    }
    static double wrap(double lon) {
        return lon > 180 ? lon - 360 : lon < -180 ? lon + 360 : lon;
    }
    static Geo result(double lon, double lat, double height, double[] out, int i) {
        if (out == null) return new Geo(lon, lat, height);
        check(lon, lat, height);
        out[i] = lon;
        out[i+1] = lat;
        out[i+2] = height;
        return null;
    }
}
