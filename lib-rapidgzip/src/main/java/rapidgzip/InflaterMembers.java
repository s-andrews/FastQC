package rapidgzip;

import java.io.EOFException;
import java.io.IOException;
import java.util.zip.CRC32;
import java.util.zip.DataFormatException;
import java.util.zip.Inflater;
import java.util.zip.ZipException;

/**
 * Decodes gzip members one after the other from a byte offset with the JDK's
 * native zlib, checking each trailer: what GZIPInputStream does, starting
 * anywhere a member starts. Like GZIPInputStream, anything after the last member
 * that isn't a valid gzip header ends the data.
 *
 * Used for the rest of the data when parallel decoding doesn't work: speculation
 * kept failing, or BGZF stopped being BGZF. Single threaded, on the reader thread.
 */
final class InflaterMembers {

	private static final int BUFFER = 256 << 10;

	private final BitReader.Source source;
	private final byte [] buffer = new byte[BUFFER];
	// File offset of buffer[0], and the unread part of the buffer [pos, end)
	private long bufferOffset;
	private int pos = 0;
	private int end = 0;
	private boolean eof = false;

	private final Inflater inflater = new Inflater(true);
	private final CRC32 crc = new CRC32();
	private long memberSize = 0;
	private boolean inMember = false;
	private boolean ended = false;
	// Compressed bytes consumed, for progress from another thread
	private volatile long position;

	InflaterMembers (BitReader.Source source, long offset) {
		this.source = source;
		this.bufferOffset = offset;
		this.position = offset;
	}

	long position () {
		return position;
	}

	int read (byte [] b, int off, int len) throws IOException {
		if (len == 0) return 0;
		while (!ended) {
			if (!inMember) {
				if (!startMember()) {
					ended = true;
					break;
				}
			}
			if (inflater.needsInput()) {
				if (pos == end && !refill()) throw new EOFException("Unexpected end of compressed data");
				inflater.setInput(buffer, pos, end - pos);
				pos = end;
			}
			int n;
			try {
				n = inflater.inflate(b, off, len);
			}
			catch (DataFormatException e) {
				throw new ZipException(e.getMessage());
			}
			position = bufferOffset + end - inflater.getRemaining();
			if (n > 0) {
				crc.update(b, off, n);
				memberSize += n;
				return n;
			}
			if (inflater.finished()) {
				pos = end - inflater.getRemaining();
				endMember();
			}
			else if (inflater.needsDictionary()) {
				throw new ZipException("Invalid deflate data: preset dictionary");
			}
		}
		inflater.end();
		return -1;
	}

	// Reads the next header, or returns false at the end of the data (or anything that isn't a header)
	private boolean startMember () throws IOException {
		// Headers with names or extra fields can be long: try what's buffered, then more
		int length;
		while ((length = Bgzf.headerLength(buffer, pos, end)) < 0) {
			if (eof || end - pos >= BUFFER) return false;
			if (!refill()) return false;
		}
		pos += length;
		position = bufferOffset + pos;
		inflater.reset();
		crc.reset();
		memberSize = 0;
		inMember = true;
		return true;
	}

	private void endMember () throws IOException {
		while (end - pos < 8) {
			if (!refill()) throw new EOFException("Unexpected end of compressed data");
		}
		int expectedCrc = readInt(pos);
		int expectedSize = readInt(pos + 4);
		pos += 8;
		position = bufferOffset + pos;
		if (expectedCrc != (int) crc.getValue() || expectedSize != (int) memberSize) {
			throw new ZipException("Corrupt GZIP trailer");
		}
		inMember = false;
	}

	private int readInt (int p) {
		return (buffer[p] & 0xFF) | (buffer[p+1] & 0xFF) << 8 | (buffer[p+2] & 0xFF) << 16 | (buffer[p+3] & 0xFF) << 24;
	}

	/**
	 * Moves the unread bytes to the start of the buffer and reads more after them.
	 * Only called when the inflater holds no input, as it reads from the buffer.
	 * Returns false if nothing more could be read.
	 */
	private boolean refill () throws IOException {
		if (eof) return false;
		int unread = end - pos;
		System.arraycopy(buffer, pos, buffer, 0, unread);
		bufferOffset += pos;
		pos = 0;
		end = unread;
		byte [] data = source.read(bufferOffset + end, BUFFER - end);
		int n = data.length;
		System.arraycopy(data, 0, buffer, end, n);
		if (n < BUFFER - unread) eof = true;
		end += n;
		return n > 0;
	}

	void close () {
		inflater.end();
	}

}
