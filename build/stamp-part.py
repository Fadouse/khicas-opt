#!/usr/bin/env python3
"""Bind the main add-in to its exact .ac2/.882 before mkg3a calculates its checksum."""
import struct
import sys
from pathlib import Path


MARKER = b'KHI2AC2!'
MAX_PART = 2500 * 1024 - 4


def signature(part):
    if not 0 < len(part) <= MAX_PART:
        raise ValueError(f'invalid second segment size {len(part)}')
    h = 2166136261
    aligned = len(part) & ~3
    for word, in struct.iter_unpack('>I', memoryview(part)[:aligned]):
        h = ((h ^ word) * 16777619) & 0xffffffff
    for byte in part[aligned:]:
        h = ((h ^ byte) * 16777619) & 0xffffffff
    return struct.pack('>II', len(part), h)


def stamp(image, part):
    if image.count(MARKER) != 1:
        raise ValueError('expected one unpatched part marker in the main image')
    return image.replace(MARKER, signature(part))


if __name__ == '__main__':
    image, part, dest = map(Path, sys.argv[1:])
    dest.write_bytes(stamp(image.read_bytes(), part.read_bytes()))
