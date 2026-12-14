"""Compare saved physical boundaries across voxel visits and a fresh process."""

import hashlib
import struct
import zlib

from restart_storage import save

# docs/planet-archive.md. The writer identity is the only nonphysical field.
ENVELOPE = struct.Struct("<8sIQII")
WRITER = struct.Struct("<Q")
CHECKSUM = struct.Struct("<I")
FORMAT_VERSION = 2
FORMAT_VERSION_OFFSET = 8
GRAPH_VERSION_OFFSET = 20
PRODUCTION_GRAPH = 0x54454E414C505244
PRODUCTION_GRAPH_VERSION = 2
CLOCK_OFFSET = 60
EXACT_SECONDS_OFFSET = CLOCK_OFFSET + struct.calcsize("<BQQ")
MATTER_HEADER = struct.Struct("<QIIII")
POINT_RECORD_BYTES = 140
MAX_ARCHIVE_BYTES = 64 * 1024 * 1024


def checked_payload_end(archive):
    signature, version, graph, graph_version, payload_size = ENVELOPE.unpack_from(archive)
    expected = (b"DeRivean", FORMAT_VERSION, PRODUCTION_GRAPH, PRODUCTION_GRAPH_VERSION)
    assert (signature, version, graph, graph_version) == expected, (signature, version, graph, graph_version)
    assert payload_size >= WRITER.size, payload_size
    payload_end = ENVELOPE.size + payload_size
    assert len(archive) == payload_end + CHECKSUM.size <= MAX_ARCHIVE_BYTES, len(archive)
    (checksum,) = CHECKSUM.unpack_from(archive, payload_end)
    assert zlib.crc32(archive[:payload_end]) == checksum, "Archive checksum mismatch"
    return payload_end


def material_record_offsets(archive):
    payload_end = checked_payload_end(archive)
    header = EXACT_SECONDS_OFFSET
    for _ in range(2):
        (size,) = struct.unpack_from("<I", archive, header)
        assert 0 < size <= payload_end - header - 4, (header, size, payload_end)
        header += 4 + size
    _, point_count, component_count, _, _ = MATTER_HEADER.unpack_from(archive, header)
    points = header + MATTER_HEADER.size
    components = points + point_count * POINT_RECORD_BYTES
    assert 0 < point_count <= component_count and components + component_count * 12 <= payload_end, (
        point_count, component_count, payload_end
    )
    return points, components


def with_replacement(archive, offset, replacement):
    payload_end = checked_payload_end(archive)
    after = offset + len(replacement)
    assert 0 <= offset < after <= payload_end, (offset, after, payload_end)
    payload = archive[:offset] + replacement + archive[after:payload_end]
    return payload + CHECKSUM.pack(zlib.crc32(payload))


def physical_bytes(archive, writer):
    payload_end = checked_payload_end(archive)
    (observed_writer,) = WRITER.unpack_from(archive, ENVELOPE.size)
    assert observed_writer == int(writer), (observed_writer, writer)
    return archive[:ENVELOPE.size] + WRITER.pack(0) + archive[ENVELOPE.size + WRITER.size:payload_end]


def read_saved(game, path, name, state, timing):
    archive = path.read_bytes()
    assert len(archive) == timing["byteCount"], (name, len(archive), timing)
    physical = physical_bytes(archive, state["runIdentity"])
    game.record(checkpoint=name, archive=timing, physicalArchiveSha256=hashlib.sha256(physical).hexdigest())
    return physical


def retain(game, archives, name, state):
    if name not in archives.slots:
        archives.slots[name] = f"s09b-{name}"
    path = archives.path(name)
    assert not path.exists(), path
    timing = save(game, archives.slots[name], state)
    return read_saved(game, path, name, state, timing)


def compare(name, expected, actual):
    if actual != expected:
        offset = next(
            (index for index, (first, second) in enumerate(zip(expected, actual)) if first != second),
            min(len(expected), len(actual)),
        )
        raise AssertionError((name, "archive byte offset", offset, expected[offset:offset + 1], actual[offset:offset + 1]))
