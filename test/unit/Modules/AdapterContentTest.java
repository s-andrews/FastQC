package test.unit.Modules;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.assertTrue;

import uk.ac.babraham.FastQC.Modules.AdapterContent;
import uk.ac.babraham.FastQC.Sequence.Sequence;

public class AdapterContentTest {

    // Illumina Universal Adapter, as long as the longest default adapter
    private static final String ADAPTER = "AGATCGGAAGAG";

    @Test
    public void testAdapterLengthReadCountsBeforeLongerRead() {
        AdapterContent module = new AdapterContent();
        module.processSequence(new Sequence(null, ADAPTER, "IIIIIIIIIIII", "@short"));
        module.processSequence(new Sequence(null, "CCCCCCCCCCCCC", "IIIIIIIIIIIII", "@long"));
        assertTrue(module.raisesError());
    }
}
