/** Prints the integers 1..N whose Math.log10 (HotSpot intrinsic) differs from StrictMath.log10
 *  (fdlibm), as "LOG10EXC <i> <hex bits of Math.log10(i)>", then a summary line. */
public final class MathLog10Exceptions {
    public static void main(String[] args) {
        int n = Integer.parseInt(args[0]);
        int count = 0;
        long h = 0;
        for (int i = 1; i <= n; i++) {
            long m = Double.doubleToRawLongBits(Math.log10(i));
            long s = Double.doubleToRawLongBits(StrictMath.log10(i));
            h = h * 1000003L + m;
            if (m != s) {
                count++;
                System.out.println("LOG10EXC " + i + " " + Long.toHexString(m));
            }
        }
        System.out.println("LOG10SUMMARY n=" + n + " exceptions=" + count + " hash=" + Long.toHexString(h)
                + " vendor=" + System.getProperty("java.vm.vendor") + " version=" + System.getProperty("java.vm.version"));
    }
}
