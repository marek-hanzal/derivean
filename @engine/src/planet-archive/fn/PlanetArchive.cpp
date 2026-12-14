#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-archive/constant/ArchiveLimits.hpp"
#include "planet-archive/fn/ArchiveGradients.hpp"
#include "planet-archive/fn/ArchiveMatter.hpp"
#include "planet-archive/fn/ArchiveNumbers.hpp"
#include "planet-archive/fn/ExactTime.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include <algorithm>
#include <array>
#include <boost/crc.hpp>
#include <stdexcept>
#include <utility>

namespace derivean::engine::planetArchive {
namespace {
using simulation::time::TimeMode;

constexpr std::array signature{std::byte{'D'}, std::byte{'e'}, std::byte{'R'}, std::byte{'i'},
                               std::byte{'v'}, std::byte{'e'}, std::byte{'a'}, std::byte{'n'}};
constexpr std::uint32_t formatVersion = 2;
constexpr std::size_t headerBytes = signature.size() + sizeof(std::uint32_t) * 3 + sizeof(std::uint64_t);
constexpr std::size_t checksumBytes = sizeof(std::uint32_t);
constexpr std::size_t metadataBytes = sizeof(std::uint64_t) * 3 + sizeof(std::uint32_t) * 2;
constexpr std::size_t clockHeaderBytes = sizeof(std::uint8_t) + sizeof(std::uint64_t) * 2;
constexpr std::size_t matterHeaderBytes = sizeof(std::uint64_t) + sizeof(std::uint32_t) * 4;

std::uint64_t materialTableBytes(MaterialCounts counts) {
    return static_cast<std::uint64_t>(counts.points) * pointRecordBytes +
           static_cast<std::uint64_t>(counts.components) * componentRecordBytes +
           static_cast<std::uint64_t>(counts.gradients) * gradientRecordBytes;
}

bool validMixingAmplitude(double amplitude) {
    return amplitude >= 0 && amplitude <= 1;
}

std::uint32_t checksum(std::span<const std::byte> bytes) {
    // CRC-32/ISO-HDLC from Boost.CRC. See docs/planet-archive.md.
    boost::crc_32_type checksum;
    checksum.process_bytes(bytes.data(), bytes.size());
    return checksum.checksum();
}

bool validGraph(GraphSchema graph) {
    return graph.identity != 0 && graph.version != 0 &&
           (graph.identity != productionGraphSchema.identity || graph == productionGraphSchema);
}

std::expected<std::span<const std::byte>, std::string> takePayload(std::span<const std::byte> bytes,
                                                                   GraphSchema expectedGraph) {
    if (bytes.size() > maximumArchiveBytes || bytes.size() < headerBytes + checksumBytes) {
        return std::unexpected("Incomplete or oversized planet archive");
    }
    if (!std::ranges::equal(bytes.first(signature.size()), signature)) {
        return std::unexpected("Unknown planet archive signature");
    }
    auto envelope = bytes.subspan(signature.size());
    if (number::take<std::uint32_t>(envelope) != formatVersion) {
        return std::unexpected("Unsupported planet archive version");
    }
    const GraphSchema actualGraph{number::take<std::uint64_t>(envelope), number::take<std::uint32_t>(envelope)};
    if (!validGraph(expectedGraph) || actualGraph != expectedGraph) {
        return std::unexpected("Incompatible planet physics graph or continuation schema version");
    }
    const auto payloadBytes = number::take<std::uint32_t>(envelope);
    if (payloadBytes != envelope.size() - checksumBytes) {
        return std::unexpected("Planet archive length does not match its header");
    }
    auto trailer = envelope.last(checksumBytes);
    if (number::take<std::uint32_t>(trailer) != checksum(bytes.first(bytes.size() - checksumBytes))) {
        return std::unexpected("Planet archive checksum mismatch");
    }
    return envelope.first(payloadBytes);
}

std::expected<void, std::string> validateTime(const simulation::time::SampleTime& time) {
    if (!simulation::time::validateSampleTime(time)) {
        return std::unexpected("Invalid committed clock mode, step count, step index or exact age");
    }
    return {};
}

} // namespace

std::expected<std::vector<std::byte>, std::string> encodeArchive(const Archive& archive, GraphSchema graph) try {
    const auto& [metadata, matter, time, layerByPoint, continuation] = archive;
    if (!validGraph(graph) || (graph == productionGraphSchema && !continuation.empty())) {
        return std::unexpected("Incompatible planet graph or continuation data");
    }
    if (!validMixingAmplitude(metadata.mixingAmplitude)) {
        return std::unexpected("Invalid archived planet mixing amplitude");
    }
    if (auto valid = validateTime(time); !valid) {
        return std::unexpected(valid.error());
    }
    const auto counts = validateArchiveMatter(archive);
    if (!counts) {
        return std::unexpected(counts.error());
    }
    std::vector<std::byte> exactTime;
    const auto& [mode, step, stepCount, elapsedSeconds] = time;
    if (auto encoded = appendExactSeconds(exactTime, elapsedSeconds); !encoded) {
        return std::unexpected(encoded.error());
    }

    const auto prefixBytes = metadataBytes + clockHeaderBytes + exactTime.size() + matterHeaderBytes;
    const auto tableBytes = materialTableBytes(*counts);
    const auto fixedBytes = headerBytes + checksumBytes + prefixBytes + tableBytes;
    if (fixedBytes > maximumArchiveBytes || continuation.size() > maximumArchiveBytes - fixedBytes) {
        return std::unexpected("Planet archive exceeds its size limit");
    }
    const auto payloadBytes = prefixBytes + tableBytes + continuation.size();
    std::vector<std::byte> bytes;
    bytes.reserve(static_cast<std::size_t>(fixedBytes + continuation.size()));
    bytes.insert(bytes.end(), signature.begin(), signature.end());
    number::append(bytes, formatVersion);
    number::append(bytes, graph.identity);
    number::append(bytes, graph.version);
    number::append(bytes, static_cast<std::uint32_t>(payloadBytes));
    const auto& [originRunIdentity, seed, initializationVersion, surfaceRefinements, mixingAmplitude] = metadata;
    number::append(bytes, originRunIdentity);
    number::append(bytes, seed);
    number::append(bytes, initializationVersion);
    number::append(bytes, static_cast<std::uint32_t>(surfaceRefinements));
    number::appendBinary64(bytes, mixingAmplitude);
    number::append(bytes, static_cast<std::uint8_t>(mode == TimeMode::DeepTime ? 0 : 1));
    number::append(bytes, step);
    number::append(bytes, stepCount);
    bytes.insert(bytes.end(), exactTime.begin(), exactTime.end());
    number::append(bytes, matter->revision);
    number::append(bytes, counts->points);
    number::append(bytes, counts->components);
    number::append(bytes, static_cast<std::uint32_t>(continuation.size()));
    number::append(bytes, counts->gradients);
    appendArchiveMatter(bytes, *matter, layerByPoint);
    bytes.insert(bytes.end(), continuation.begin(), continuation.end());
    number::append(bytes, checksum(bytes));
    return bytes;
} catch (const std::bad_alloc&) {
    return std::unexpected("Planet archive encoding allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("Planet archive encoding capacity exceeded");
}

std::expected<Archive, std::string> decodeArchive(std::span<const std::byte> bytes, GraphSchema expectedGraph) try {
    auto payload = takePayload(bytes, expectedGraph);
    if (!payload) {
        return std::unexpected(payload.error());
    }
    if (payload->size() < metadataBytes + clockHeaderBytes) {
        return std::unexpected("Missing planet metadata or clock");
    }
    Archive archive{{number::take<std::uint64_t>(*payload), number::take<std::uint64_t>(*payload),
                     number::take<std::uint32_t>(*payload), number::take<std::uint32_t>(*payload),
                     number::takeBinary64(*payload)},
                    {},
                    {},
                    {},
                    {}};
    if (!validMixingAmplitude(archive.metadata.mixingAmplitude)) {
        return std::unexpected("Invalid archived planet mixing amplitude");
    }
    const auto mode = number::take<std::uint8_t>(*payload);
    if (mode > 1) {
        return std::unexpected("Unknown planet time mode");
    }
    archive.time.mode = mode == 0 ? TimeMode::DeepTime : TimeMode::DayTime;
    archive.time.step = number::take<std::uint64_t>(*payload);
    archive.time.stepCount = number::take<std::uint64_t>(*payload);
    auto time = takeExactSeconds(*payload);
    if (!time) {
        return std::unexpected(time.error());
    }
    archive.time.elapsedSeconds = std::move(*time);
    if (auto valid = validateTime(archive.time); !valid) {
        return std::unexpected(valid.error());
    }
    if (payload->size() < matterHeaderBytes) {
        return std::unexpected("Missing matter and continuation dimensions");
    }
    const auto revision = number::take<std::uint64_t>(*payload);
    const auto pointCount = number::take<std::uint32_t>(*payload);
    const auto componentCount = number::take<std::uint32_t>(*payload);
    const auto continuationBytes = number::take<std::uint32_t>(*payload);
    const MaterialCounts counts{pointCount, componentCount, number::take<std::uint32_t>(*payload)};
    if (materialTableBytes(counts) + continuationBytes != payload->size() || counts.components < counts.points) {
        return std::unexpected("Inconsistent lengths of material and continuation records");
    }
    if (expectedGraph == productionGraphSchema && continuationBytes != 0) {
        return std::unexpected("Unexpected continuation data for the current planet graph");
    }
    if (auto restored = takeArchiveMatter(*payload, revision, counts, archive); !restored) {
        return std::unexpected(restored.error());
    }
    archive.continuation.assign(payload->begin(), payload->end());
    return archive;
} catch (const std::bad_alloc&) {
    return std::unexpected("Planet archive decoding allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("Planet archive decoding capacity exceeded");
}

} // namespace derivean::engine::planetArchive
