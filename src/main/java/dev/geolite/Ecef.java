package dev.geolite;

/** 地心地固直角坐标，单位米。 */
public record Ecef(double x, double y, double z) {
    public Ecef {
        check(x, y, z);
    }

    static void check(double x, double y, double z) {
        if (!Double.isFinite(x) || !Double.isFinite(y) || !Double.isFinite(z))
            throw new IllegalArgumentException("Invalid ECEF");
    }

    // The scalar API requests a record. Array calls validate before the first write.
    static Ecef result(double x, double y, double z, double[] out, int i) {
        if (out == null) return new Ecef(x, y, z);
        check(x, y, z);
        out[i] = x;
        out[i+1] = y;
        out[i+2] = z;
        return null;
    }
}
