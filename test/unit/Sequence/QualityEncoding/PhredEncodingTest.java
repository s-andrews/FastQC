package test.unit.Sequence.QualityEncoding;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;

import uk.ac.babraham.FastQC.FastQCConfig;
import uk.ac.babraham.FastQC.Sequence.QualityEncoding.PhredEncoding;

@Isolated
public class PhredEncodingTest {
    @Test
    public void testWarningUsesDefaultOffset() {
        FastQCConfig config = FastQCConfig.getInstance();
        boolean previousPhred64 = config.phred64;
        PrintStream previousErr = System.err;
        ByteArrayOutputStream warning = new ByteArrayOutputStream();
        try (PrintStream capture = new PrintStream(warning)) {
            config.phred64 = false;
            System.setErr(capture);
            assertEquals(33, PhredEncoding.getFastQEncodingOffset('I').offset());
        } finally {
            System.setErr(previousErr);
            config.phred64 = previousPhred64;
        }
        String message = warning.toString();
        assertTrue(message.contains("Phred33"), message);
        assertTrue(message.contains("lowest quality is 40 "), message);
    }
}
