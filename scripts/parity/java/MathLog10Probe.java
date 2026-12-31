/** Prints, for integers 1..N, the ones whose Math.log10 differs from StrictMath.log10, and the
 *  bits of Math.log10 for a fixed sample, so a host libm can be compared with HotSpot. */
public final class MathLog10Probe {
    public static void main(String[] args) {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : (1 << 20);
        long h = 0;
        int diffStrict = 0;
        StringBuilder sb = new StringBuilder();
        for (int i = 1; i <= n; i++) {
            double v = Math.log10(i);
            h = h * 1000003L + Double.doubleToRawLongBits(v);
            if (Double.doubleToRawLongBits(v) != Double.doubleToRawLongBits(StrictMath.log10(i))) {
                diffStrict++;
            }
            sb.append(Long.toHexString(Double.doubleToRawLongBits(v))).append('\n');
        }
        System.err.println("java Math.log10 1.." + n + " hash " + Long.toHexString(h) + " differs from StrictMath at " + diffStrict);
        System.out.print(sb);
    }
}
