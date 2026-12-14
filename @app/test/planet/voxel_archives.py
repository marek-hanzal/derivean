"""Compare saved physical boundaries across voxel visits and a fresh process."""

import hashlib
import struct
import zlib

from restart_storage import save

# docs/planet-archive.md. The writer identity is the only nonphysical field.
ENVELOPE = struct.Struct("<8sIQII")
WRITER = struct.Struct("<Q")
METADATA = struct.Struct("<QQIId")
CLOCK = struct.Struct("<BQQ")
CHECKSUM = struct.Struct("<I")
POINT_CORNERS = struct.Struct("<12d")
POINT_HEADER_BYTES = struct.calcsize("<III")
FORMAT_VERSION = 2
FORMAT_VERSION_OFFSET = 8
GRAPH_VERSION_OFFSET = 20
PRODUCTION_GRAPH = 0x54454E414C505244
PRODUCTION_GRAPH_VERSION = 3
CLOCK_OFFSET = ENVELOPE.size + METADATA.size
EXACT_SECONDS_OFFSET = CLOCK_OFFSET + CLOCK.size
MATTER_HEADER = struct.Struct("<QIIII")
POINT_RECORD_BYTES = 140
COMPONENT_RECORD_BYTES = 12
GRADIENT_RECORD_BYTES = 29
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


def material_tables(archive):
    payload_end = checked_payload_end(archive)
    header = EXACT_SECONDS_OFFSET
    for _ in range(2):
        (size,) = struct.unpack_from("<I", archive, header)
        assert 0 < size <= payload_end - header - 4, (header, size, payload_end)
        header += 4 + size
    revision, point_count, component_count, continuation_bytes, gradient_count = MATTER_HEADER.unpack_from(archive, header)
    points = header + MATTER_HEADER.size
    components = points + point_count * POINT_RECORD_BYTES
    gradients = components + component_count * COMPONENT_RECORD_BYTES
    assert 0 < point_count <= component_count, (point_count, component_count)
    assert gradients + gradient_count * GRADIENT_RECORD_BYTES + continuation_bytes == payload_end, (
        gradient_count, continuation_bytes, payload_end
    )
    return {
        "pointOffset": points,
        "componentOffset": components,
        "gradientOffset": gradients,
        "revision": revision,
        "pointCount": point_count,
        "componentCount": component_count,
        "gradientCount": gradient_count,
        "continuationBytes": continuation_bytes,
    }


def archived_geometry(archive):
    tables = material_tables(archive)
    start = tables["pointOffset"] + POINT_HEADER_BYTES
    for point in range(tables["pointCount"]):
        coordinates = POINT_CORNERS.unpack_from(archive, start + point * POINT_RECORD_BYTES)
        yield tuple(tuple(coordinates[corner : corner + 3]) for corner in range(0, len(coordinates), 3))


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
    tables = material_tables(archive)
    _, seed, mixing_version, refinement, amplitude = METADATA.unpack_from(archive, ENVELOPE.size)
    assert (seed, mixing_version, refinement, amplitude) == (
        int(state["seed"]), state["initializationVersion"], state["surfaceRefinements"], state["mixingAmplitude"]
    ), (name, state)
    mode, step, step_count = CLOCK.unpack_from(archive, CLOCK_OFFSET)
    assert (mode, step, step_count, tables["revision"]) == (
        int(state["timeMode"] == "dayTime"), int(state["step"]), int(state["stepCount"]), int(state["revision"])
    ), (name, state, tables)
    assert tables["pointCount"] == state["pointCount"] and tables["componentCount"] == 2 * state["pointCount"], tables
    assert tables["continuationBytes"] == 0, tables
    # S10 retains uniform composition and internal energy density, with up to three momentum rows.
    assert 0 <= tables["gradientCount"] <= 3 * tables["pointCount"], tables
    if step == 0:
        assert tables["gradientCount"] == 0, tables
    game.record(checkpoint=name, archive=timing, tables=tables, physicalArchiveSha256=hashlib.sha256(physical).hexdigest())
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
