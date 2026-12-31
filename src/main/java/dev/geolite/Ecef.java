package dev.geolite;

/** 地心地固直角坐标，单位米。 */
public record Ecef(double x, double y, double z) {
    public Ecef {
        if (!Double.isFinite(x) || !Double.isFinite(y) || !Double.isFinite(z))
            throw new IllegalArgumentException("Invalid ECEF");
    }
}
