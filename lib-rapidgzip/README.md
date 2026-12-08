# lib-rapidgzip

Parallel decompression of gzip files in pure Java, following the
approach of [rapidgzip](https://github.com/mxmlnkn/rapidgzip) (Knespel & Brunst, *Rapidgzip:
Parallel Decompression and Seeking in Gzip Files Using Cache Prefetching*, HPDC 2023).

```java
try (InputStream in = new RapidGzipInputStream(Path.of("reads.fastq.gz"), threads)) {
    // same bytes as new GZIPInputStream(new FileInputStream(...))
}
```

## How it works

1. The compressed file is split into chunks (1 MB by default).
2. For each chunk, a worker thread looks for the first deflate block boundary in it. Every bit
   offset is checked for a valid non-final dynamic Huffman block header: block type, symbol counts,
   a complete precode, valid code length runs and valid literal/length and distance codes with an
   end-of-block code (`BlockFinder`).
3. The worker decodes from there up to the first block boundary in the next chunk without knowing
   the 32 KB of output preceding it. References into that window are output as 16-bit markers;
   once the last 32 KB of output contain no marker, decoding switches to plain bytes
   (`DeflateDecoder`). Gzip member boundaries are handled inside chunks.
4. The reader takes chunks in order. A chunk is only used if it starts exactly where the previous
   chunk ended, which proves its start was a real block boundary. The window for the next chunk is
   resolved from the last 32 KB of this one, and the full marker replacement of the chunk runs on the
   worker pool (`Chunk`, `RapidGzipInputStream`).
5. Whatever speculation can't cover (a false or missed block start) is decoded sequentially with
   the known window.
6. The CRC32 and size in every member trailer are checked, so the output is exactly what a
   sequential decoder produces.

### BGZF and other files speculation can't split

BGZF (bgzip, htslib, and bcl2fastq by default) is a series of gzip members of up to 64 KB, each
usually a single *final* deflate block, which step 2 never looks for: every chunk would fail and be
decoded sequentially, with the workers spending CPU on nothing. BGZF headers carry each member's
size (the `BC` extra subfield), so when the first header has one, members are grouped instead into
batches of about a chunk which the workers decode with the JDK's native zlib, checking each
member's CRC32 and size (`Bgzf`). A batch that fails to decode, and whatever follows the last BGZF
member, are decoded sequentially by `InflaterMembers` (native zlib, one member after the other),
which gives `GZIPInputStream`'s output or error.

Other files can defeat speculation too, e.g. small members without `BC`. After 4 chunks in a row
are dropped, speculation stops: the current member is decoded to its end and the rest by
`InflaterMembers`, so no CPU is wasted and decoding runs at zlib's single-threaded speed.

Decompression alone of 4M reads of a 150 bp RNA-seq run (1.27 GB) on 4 threads, x86 Linux, Java 21:

| Layout | Before | After |
|---|---|---|
| gzip / pigz / 1 MB members (speculation works) | 1.7–2.1 s | unchanged |
| BGZF | 9.8 s, all chunks sequential | 1.1 s (zcat: 7.4 s) |
| 64 KB members without `BC` | 9.8 s, all chunks sequential | 3.8 s |

Like `GZIPInputStream`, multiple members are decoded as one stream, the optional header CRC is
checked, and data after the last member which isn't a gzip header is ignored.

It needs random access to the file, so it works on files, not on pipes.

## Build

Java 21+. `./gradlew test` runs the tests, which compare the output with `GZIPInputStream` over
deflate levels and strategies, mixed block types, multiple members, header flags, corrupt and
truncated data, thread counts and chunk sizes.
