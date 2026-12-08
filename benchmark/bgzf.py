#!/usr/bin/env python3
"""
Recompresses a gzip file as BGZF with zlib: members of 65280 input bytes, each with a
BC extra subfield holding its size, then the empty EOF member, as bgzip and bcl2fastq
write them.

zlib compresses each 64KB member of FASTQ into a single final deflate block, which is
the case parallel speculative decoding can't split. bgzip built with libdeflate (eg
Homebrew's) splits members into several blocks, so it doesn't reproduce that case.

Usage: bgzf.py in.fastq.gz out.fastq.gz
"""
import gzip
import struct
import sys
import zlib

BLOCK = 65280


def member(data):
    c = zlib.compressobj(6, zlib.DEFLATED, -15)
    body = c.compress(data) + c.flush()
    bsize = 18 + len(body) + 8 - 1
    header = (b'\x1f\x8b\x08\x04' + b'\x00' * 4 + b'\x00\xff'
              + struct.pack('<H', 6) + b'BC' + struct.pack('<HH', 2, bsize))
    return header + body + struct.pack('<II', zlib.crc32(data) & 0xffffffff, len(data) & 0xffffffff)


def main(src, dst):
    with gzip.open(src, 'rb') as f, open(dst, 'wb') as out:
        while True:
            data = f.read(BLOCK)
            if not data:
                break
            out.write(member(data))
        out.write(member(b''))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
