package dev.geolite;

/** 投影平面坐标，先东后北（米）。国内测量习惯 X=北，Y=东。 */
public record Grid(double east, double north) {
    public Grid {
        check(east, north);
    }
    static void check(double east, double north) {
        if (!Double.isFinite(east) || !Double.isFinite(north)) throw new IllegalArgumentException("Invalid grid point");
    }
    public static Grid fromSurveyXY(double x, double y) { return new Grid(y, x); }
    public double surveyX() { return north; }
    public double surveyY() { return east; }
}
