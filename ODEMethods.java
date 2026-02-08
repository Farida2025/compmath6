public class ODEMethods {

    @FunctionalInterface
    public interface ODEFunction {
        double f(double x, double y);
    }

    @FunctionalInterface
    public interface DerivativeFunction {
        double d(double x, double y);
    }

    public static final class Point {
        public final double x;
        public final double y;
        public Point(double x, double y) { this.x = x; this.y = y; }
        @Override public String toString() { return String.format("(%.6f, %.6f)", x, y); }
    }

    public static Point[] euler(ODEFunction f, double x0, double y0, double xEnd, double h) {
        Point[] pts = init(x0, y0, xEnd, h);
        double x = x0, y = y0;

        for (int i = 0; i < pts.length - 1; i++) {
            double hi = step(x, xEnd, h);
            y = y + hi * f.f(x, y);
            x = x + hi;
            pts[i + 1] = new Point(x, y);
        }
        return pts;
    }

    public static Point[] modifiedEuler(ODEFunction f, double x0, double y0, double xEnd, double h) {
        Point[] pts = init(x0, y0, xEnd, h);
        double x = x0, y = y0;

        for (int i = 0; i < pts.length - 1; i++) {
            double hi = step(x, xEnd, h);
            double k1 = f.f(x, y);
            double yp = y + hi * k1;
            double k2 = f.f(x + hi, yp);

            y = y + (hi / 2.0) * (k1 + k2);
            x = x + hi;
            pts[i + 1] = new Point(x, y);
        }
        return pts;
    }

    public static Point[] rk3(ODEFunction f, double x0, double y0, double xEnd, double h) {
        Point[] pts = init(x0, y0, xEnd, h);
        double x = x0, y = y0;

        for (int i = 0; i < pts.length - 1; i++) {
            double hi = step(x, xEnd, h);

            double k1 = f.f(x, y);
            double k2 = f.f(x + hi / 2.0, y + (hi / 2.0) * k1);
            double k3 = f.f(x + hi,       y - hi * k1 + 2.0 * hi * k2);

            y = y + (hi / 6.0) * (k1 + 4.0 * k2 + k3);
            x = x + hi;
            pts[i + 1] = new Point(x, y);
        }
        return pts;
    }

    public static Point[] rk4(ODEFunction f, double x0, double y0, double xEnd, double h) {
        Point[] pts = init(x0, y0, xEnd, h);
        double x = x0, y = y0;

        for (int i = 0; i < pts.length - 1; i++) {
            double hi = step(x, xEnd, h);

            double k1 = f.f(x, y);
            double k2 = f.f(x + hi / 2.0, y + (hi / 2.0) * k1);
            double k3 = f.f(x + hi / 2.0, y + (hi / 2.0) * k2);
            double k4 = f.f(x + hi,       y + hi * k3);

            y = y + (hi / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
            x = x + hi;
            pts[i + 1] = new Point(x, y);
        }
        return pts;
    }

    public static Point[] taylor(
            ODEFunction f,
            DerivativeFunction[] higherDerivatives,
            double x0, double y0, double xEnd, double h
    ) {
        Point[] pts = init(x0, y0, xEnd, h);
        double x = x0, y = y0;

        for (int i = 0; i < pts.length - 1; i++) {
            double hi = step(x, xEnd, h);

            double sum = hi * f.f(x, y);
            double hiPow = hi * hi;

            for (int k = 0; k < higherDerivatives.length; k++) {
                int order = k + 2;
                sum += (hiPow / factorial(order)) * higherDerivatives[k].d(x, y);
                hiPow *= hi;
            }

            y = y + sum;
            x = x + hi;
            pts[i + 1] = new Point(x, y);
        }
        return pts;
    }

    private static Point[] init(double x0, double y0, double xEnd, double h) {
        if (h <= 0) throw new IllegalArgumentException("h must be > 0");
        if (xEnd < x0) throw new IllegalArgumentException("xEnd must be >= x0");
        int n = (int) Math.ceil((xEnd - x0) / h);
        Point[] pts = new Point[n + 1];
        pts[0] = new Point(x0, y0);
        return pts;
    }

    private static double step(double x, double xEnd, double h) {
        double rem = xEnd - x;
        return rem < h ? rem : h;
    }

    private static double factorial(int n) {
        double r = 1.0;
        for (int i = 2; i <= n; i++) r *= i;
        return r;
    }

    public static void main(String[] args) {
        ODEFunction f = (x, y) -> y;

        Point[] e  = euler(f, 0, 1, 1, 0.1);
        Point[] me = modifiedEuler(f, 0, 1, 1, 0.1);
        Point[] r3 = rk3(f, 0, 1, 1, 0.1);
        Point[] r4 = rk4(f, 0, 1, 1, 0.1);

        System.out.println("Euler y(1) = " + e[e.length - 1].y);
        System.out.println("ModEuler y(1) = " + me[me.length - 1].y);
        System.out.println("RK3 y(1) = " + r3[r3.length - 1].y);
        System.out.println("RK4 y(1) = " + r4[r4.length - 1].y);

        DerivativeFunction[] derivs = new DerivativeFunction[] { (x, y) -> y };
        Point[] t2 = taylor(f, derivs, 0, 1, 1, 0.1);
        System.out.println("Taylor2 y(1) = " + t2[t2.length - 1].y);
    }
}
