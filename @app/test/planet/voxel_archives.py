"""Compare saved physical boundaries across voxel visits and a fresh process."""

import hashlib
import struct
import zlib

from restart_storage import save

# Version 1 of docs/planet-archive.md. The first eight bytes of the payload
# identify the writer process. Keep every other byte, including the graph and clock.
ENVELOPE = struct.Struct("<8sIQII")
WRITER = struct.Struct("<Q")
CHECKSUM = struct.Struct("<I")


def physical_bytes(archive, writer):
    signature, version, _, _, payload_size = ENVELOPE.unpack_from(archive)
    assert (signature, version) == (b"DeRivean", 1), (signature, version)
    assert payload_size >= WRITER.size, payload_size
    assert len(archive) == ENVELOPE.size + payload_size + CHECKSUM.size, len(archive)
    payload_end = len(archive) - CHECKSUM.size
    (checksum,) = CHECKSUM.unpack_from(archive, payload_end)
    assert zlib.crc32(archive[:payload_end]) == checksum, "Archive checksum mismatch"
    (observed_writer,) = WRITER.unpack_from(archive, ENVELOPE.size)
    assert observed_writer == int(writer), (observed_writer, writer)
    return archive[:ENVELOPE.size] + WRITER.pack(0) + archive[ENVELOPE.size + WRITER.size:payload_end]


def retain(game, archives, name, state):
    if name not in archives.slots:
        archives.slots[name] = f"s09b-{name}"
    path = archives.path(name)
    assert not path.exists(), path
    timing = save(game, archives.slots[name], state)
    archive = path.read_bytes()
    assert len(archive) == timing["byteCount"], (name, len(archive), timing)
    physical = physical_bytes(archive, state["runIdentity"])
    game.record(checkpoint=name, archive=timing, physicalArchiveSha256=hashlib.sha256(physical).hexdigest())
    return physical


def compare(name, expected, actual):
    if actual != expected:
        offset = next(
            (index for index, (first, second) in enumerate(zip(expected, actual)) if first != second),
            min(len(expected), len(actual)),
        )
        raise AssertionError((name, "archive byte offset", offset, expected[offset:offset + 1], actual[offset:offset + 1]))
