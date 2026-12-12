package test.integration;

import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.ZipFile;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import test.integration.cli.Cli;
import test.integration.cli.CliScenario;

class PerTileQualityTest {
    @TempDir
    Path output;

    @Test
    void ignoresUnobservedBasesWhenComparingTiles() throws Exception {
        String report = runFastqc("5".repeat(90), "5".repeat(100));
        assertTrue(report.contains(">>Per tile sequence quality\tpass\n"));
        assertTrue(report.contains("1101\t90-91\t0.0\n"));
        assertTrue(report.contains("1101\t92-93\tNaN\n"));
        assertTrue(report.contains("1102\t92-93\t0.0\n"));
    }

    @Test
    void includesObservedZeroQualityBases() throws Exception {
        String report = runFastqc("!!", "????");
        assertTrue(report.contains(">>Per tile sequence quality\tfail\n"));
        assertTrue(report.contains("1101\t2\t-15.0\n"));
        assertTrue(report.contains("1102\t2\t15.0\n"));
    }

    private String runFastqc(String shortQuality, String longQuality) throws Exception {
        Path input = output.resolve("tiles.fastq");
        Files.writeString(input,
                "@INST:1:FC:1:1101:1:100\n" + "A".repeat(shortQuality.length()) + "\n+\n" + shortQuality + "\n"
                + "@INST:1:FC:1:1102:1:100\n" + "A".repeat(longQuality.length()) + "\n+\n" + longQuality + "\n");
        CliScenario scenario = new CliScenario(new String[] { "fastqc.output_dir=" + output });
        scenario.FastqFilePath = input.toString();
        Cli.Execute(scenario).assertSuccess();

        try (ZipFile zip = new ZipFile(output.resolve("tiles_fastqc.zip").toFile())) {
            try (InputStream report = zip.getInputStream(zip.getEntry("tiles_fastqc/fastqc_data.txt"))) {
                return new String(report.readAllBytes(), StandardCharsets.UTF_8);
            }
        }
    }
}
