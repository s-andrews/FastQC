package rapidgzip;

import java.util.zip.CRC32;

/**
 * Gzip member headers in a byte array, and the BGZF block size they may carry.
 *
 * BGZF (bgzip, bcl2fastq, htslib) is a series of gzip members of up to 64KB, each
 * usually a single final deflate block, with a "BC" extra subfield holding the
 * member's total size - 1 (BSIZE). The block finder only looks for non-final
 * blocks, so speculative decoding finds nothing in BGZF; but BSIZE gives where
 * every member starts, and members decode independently.
 */
final class Bgzf {

	private static final int FHCRC = 2;
	private static final int FEXTRA = 4;
	private static final int FNAME = 8;
	private static final int FCOMMENT = 16;

	// A BGZF member is at least its 18 byte header, an empty deflate block and the 8 byte trailer
	private static final int MIN_MEMBER = 18 + 2 + 8;

	private Bgzf () {}

	/**
	 * Length of the gzip header at data[pos], or -1 if there isn't a valid one within
	 * [pos, end), with the same checks as {@link GzipHeader#skip} (including the header CRC).
	 */
	static int headerLength (byte [] data, int pos, int end) {
		if (end - pos < 10) return -1;
		if ((data[pos] & 0xFF) != 0x1f || (data[pos+1] & 0xFF) != 0x8b || data[pos+2] != 8) return -1;
		int flags = data[pos+3] & 0xFF;
		int p = pos + 10;
		if ((flags & FEXTRA) != 0) {
			if (end - p < 2) return -1;
			p += 2 + ((data[p] & 0xFF) | (data[p+1] & 0xFF) << 8);
		}
		if ((flags & FNAME) != 0) p = skipString(data, p, end);
		if (p >= 0 && (flags & FCOMMENT) != 0) p = skipString(data, p, end);
		if (p < 0) return -1;
		if ((flags & FHCRC) != 0) {
			if (end - p < 2) return -1;
			CRC32 crc = new CRC32();
			crc.update(data, pos, p - pos);
			if (((data[p] & 0xFF) | (data[p+1] & 0xFF) << 8) != ((int) crc.getValue() & 0xFFFF)) return -1;
			p += 2;
		}
		return p <= end ? p - pos : -1;
	}

	// Past the zero ending a string starting at p, or -1 if it doesn't end before end
	private static int skipString (byte [] data, int p, int end) {
		while (p < end) {
			if (data[p++] == 0) return p;
		}
		return -1;
	}

	/**
	 * Total length of the BGZF member whose header is at data[pos] (BSIZE + 1), or -1
	 * if there isn't a valid gzip header there with a BC subfield, or the size it gives
	 * can't hold the header, an empty block and the trailer. The size is only a claim:
	 * decoding the member checks it.
	 */
	static int memberLength (byte [] data, int pos, int end) {
		int header = headerLength(data, pos, end);
		if (header < 0 || (data[pos+3] & FEXTRA) == 0) return -1;
		int p = pos + 12;
		int extraEnd = p + ((data[pos+10] & 0xFF) | (data[pos+11] & 0xFF) << 8);
		while (p + 4 <= extraEnd) {
			int length = (data[p+2] & 0xFF) | (data[p+3] & 0xFF) << 8;
			if (data[p] == 'B' && data[p+1] == 'C' && length == 2 && p + 6 <= extraEnd) {
				int size = ((data[p+4] & 0xFF) | (data[p+5] & 0xFF) << 8) + 1;
				return size >= Math.max(MIN_MEMBER, header + 10) ? size : -1;
			}
			p += 4 + length;
		}
		return -1;
	}

}
