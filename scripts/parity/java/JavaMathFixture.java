import java.io.BufferedWriter;
import java.io.FileWriter;
import java.util.SplittableRandom;

/**
 * Writes `log <x> <Math.log(x)>` and `exp <x> <Math.exp(x)>` lines (raw bits, hex) for the
 * gatk-rs HotSpot libm ports (gatk-haplotypecaller/src/hotspot_log.rs, hotspot_exp.rs).
 * Run on the JVM GATK 4.4.0.0 ships with: `java JavaMathFixture.java out.txt [n]`.
 */
public class JavaMathFixture {
    public static void main(String[] args) throws Exception {
        int n = args.length > 1 ? Integer.parseInt(args[1]) : 1_000_000;
        SplittableRandom rng = new SplittableRandom(20270102L);
        double sink = 0;
        // Warm up so the JIT-compiled callers are in use as well as the interpreter; both call the
        // same stub, and the fixture would show it if they did not.
        for (int i = 0; i < 2_000_000; i++) {
            double v = rng.nextDouble() * 50;
            sink += Math.log(v) + Math.exp(-v);
        }
        try (BufferedWriter w = new BufferedWriter(new FileWriter(args[0]), 1 << 20)) {
            double[] edges = {0.0, -0.0, 1.0, -1.0, Double.MIN_VALUE, Double.MIN_NORMAL,
                Double.MAX_VALUE, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY,
                0.5, 2.0, Math.E, 1e-300, 1e-310, 709.78, 709.79, -745.13, -745.14, -708.4,
                -708.39, 1e-17, -1e-17, 3e-300, 1.0000000000000002, 0.9999999999999999};
            for (double v : edges) {
                line(w, "log", v, Math.log(v));
                line(w, "exp", v, Math.exp(v));
            }
            for (int i = 0; i < n; i++) {
                // log: uniform bits over positive finite doubles, probabilities, and values near 1.
                double a = Double.longBitsToDouble(rng.nextLong(0x7ff0000000000000L));
                double p = rng.nextDouble();
                double c = 1.0 + (rng.nextDouble() - 0.5) * Math.pow(2, -rng.nextInt(1, 40));
                line(w, "log", a, Math.log(a));
                line(w, "log", p, Math.log(p));
                line(w, "log", c, Math.log(c));
                // exp: the whole finite range, log-space likelihoods, and small arguments.
                double e = (rng.nextDouble() - 0.5) * 1500;
                double l = -rng.nextDouble() * 60;
                double s = (rng.nextDouble() - 0.5) * Math.pow(2, -rng.nextInt(1, 60));
                line(w, "exp", e, Math.exp(e));
                line(w, "exp", l, Math.exp(l));
                line(w, "exp", s, Math.exp(s));
            }
        }
        System.err.println("sink " + sink + " cpu " + System.getProperty("os.arch"));
    }

    static void line(BufferedWriter w, String op, double x, double y) throws Exception {
        w.write(op);
        w.write(' ');
        w.write(Long.toHexString(Double.doubleToRawLongBits(x)));
        w.write(' ');
        w.write(Long.toHexString(Double.doubleToRawLongBits(y)));
        w.write('\n');
    }
}
