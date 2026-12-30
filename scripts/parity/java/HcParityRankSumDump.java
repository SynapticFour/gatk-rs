import htsjdk.samtools.Cigar;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.VariantContext;
import java.lang.reflect.Field;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.OptionalDouble;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.tools.walkers.annotator.BaseQualityRankSumTest;
import org.broadinstitute.hellbender.tools.walkers.annotator.InfoFieldAnnotation;
import org.broadinstitute.hellbender.tools.walkers.annotator.ReadPosRankSumTest;
import org.broadinstitute.hellbender.tools.walkers.annotator.VariantAnnotatorEngine;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerGenotypingEngine;
import org.broadinstitute.hellbender.utils.QualityUtils;
import org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods;
import org.broadinstitute.hellbender.utils.read.GATKRead;

/**
 * TEST-ONLY live dump of the rank-sum inputs ({@code RankSumTest.fillQualsFromLikelihood}).
 * Installed as the sole INFO annotation on a live {@link HaplotypeCallerEngine}; returns the
 * production {@link ReadPosRankSumTest} result unchanged.
 *
 * <p>Line format (tab separated), one per read of the annotation likelihoods, matching the
 * gatk-rs {@code GATK_RS_RANKSUM_DUMP} lines:
 * {@code ranksum contig:pos vc_end qname flags class informative readpos baseq mq start cigar}.
 */
public final class HcParityRankSumDump implements InfoFieldAnnotation {

    private static final ReadPosRankSumTest READ_POS = new ReadPosRankSumTest();

    public static void installOn(final HaplotypeCallerEngine engine) throws Exception {
        final VariantAnnotatorEngine dumping =
                new VariantAnnotatorEngine(
                        Collections.singletonList(new HcParityRankSumDump()),
                        null,
                        Collections.emptyList(),
                        false,
                        false);
        final Field ae = HaplotypeCallerEngine.class.getDeclaredField("annotationEngine");
        ae.setAccessible(true);
        ae.set(engine, dumping);
        final Field ge = HaplotypeCallerEngine.class.getDeclaredField("genotypingEngine");
        ge.setAccessible(true);
        ((HaplotypeCallerGenotypingEngine) ge.get(engine)).setAnnotationEngine(dumping);
    }

    @Override
    public List<String> getKeyNames() {
        return READ_POS.getKeyNames();
    }

    @Override
    public Map<String, Object> annotate(
            final ReferenceContext ref,
            final VariantContext vc,
            final AlleleLikelihoods<GATKRead, Allele> likelihoods) {
        if (likelihoods != null && vc != null) {
            final StringBuilder out = new StringBuilder();
            for (final AlleleLikelihoods<GATKRead, Allele>.BestAllele best :
                    likelihoods.bestAllelesBreakingTies()) {
                final GATKRead read = best.evidence;
                final Allele allele = best.allele;
                final String cls =
                        allele == null
                                ? "other"
                                : allele.isReference() ? "ref" : vc.hasAllele(allele) ? "alt" : "other";
                final int mq = read.getMappingQuality();
                final boolean usable = mq != 0 && mq != QualityUtils.MAPPING_QUALITY_UNAVAILABLE;
                String readPos = "NA";
                String baseQ = "NA";
                if (usable) {
                    if (read.getSoftStart() <= vc.getEnd() + 1 && read.getSoftEnd() >= vc.getStart()) {
                        readPos = fmt(ReadPosRankSumTest.getReadPosition(read, vc));
                    }
                    baseQ = fmt(BaseQualityRankSumTest.getReadBaseQuality(read, vc));
                }
                final Cigar cigar = read.getCigar();
                out.append("ranksum\t")
                        .append(vc.getContig()).append(':').append(vc.getStart()).append('\t')
                        .append(vc.getEnd()).append('\t')
                        .append(read.getName()).append('\t')
                        .append(read.getFlags()).append('\t')
                        .append(cls).append('\t')
                        .append(best.isInformative()).append('\t')
                        .append(readPos).append('\t')
                        .append(baseQ).append('\t')
                        .append(usable ? Integer.toString(mq) : "NA").append('\t')
                        .append(read.getStart()).append('\t')
                        .append(cigar == null ? "*" : cigar.toString())
                        .append('\n');
            }
            System.out.print(out);
        }
        return READ_POS.annotate(ref, vc, likelihoods);
    }

    private static String fmt(final OptionalDouble v) {
        if (!v.isPresent()) {
            return "NA";
        }
        final double d = v.getAsDouble();
        return d == Math.rint(d) ? Long.toString((long) d) + ".0" : Double.toString(d);
    }
}
