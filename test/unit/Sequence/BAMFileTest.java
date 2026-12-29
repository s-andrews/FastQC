package test.unit.Sequence;

import static org.junit.jupiter.api.Assertions.assertEquals;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import uk.ac.babraham.FastQC.Sequence.SequenceFactory;
import uk.ac.babraham.FastQC.Sequence.SequenceFile;

public class BAMFileTest {

    private static final String HEADER = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n";

    @TempDir
    Path tempDir;

    private List<String> readSequences(String... records) throws Exception {
        Path sam = tempDir.resolve("test.sam");
        Files.write(sam, (HEADER + String.join("\n", records) + "\n").getBytes());

        List<String> sequences = new ArrayList<String>();
        SequenceFile file = SequenceFactory.getSequenceFile(sam.toFile());
        while (file.hasNext()) {
            sequences.add(file.next().getSequence());
        }
        return sequences;
    }

    private static String record(String name, int flag, String sequence, String qualities) {
        return name + "\t" + flag + "\tchr1\t10\t60\t8M\t*\t0\t0\t" + sequence + "\t" + qualities;
    }

    @Test
    public void skips_secondary_and_supplementary_alignments_without_a_sequence() throws Exception {
        assertEquals(Arrays.asList("ACGTACGG", "TTGACCAA"), readSequences(
            record("read1", 0, "ACGTACGG", "IIIIIIII"),
            record("read1", 256, "*", "*"),
            record("read1", 2048, "*", "*"),
            record("read2", 0, "TTGACCAA", "IIIIIIII"),
            record("read2", 272, "*", "*")
        ));
    }

    @Test
    public void keeps_secondary_alignments_with_a_sequence() throws Exception {
        assertEquals(Arrays.asList("ACGTACGG", "ACGTACGG"), readSequences(
            record("read1", 0, "ACGTACGG", "IIIIIIII"),
            record("read1", 256, "ACGTACGG", "IIIIIIII")
        ));
    }
}
