#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-archive/constant/ArchiveLimits.hpp"
#include "planet-archive/fn/ArchiveMatter.hpp"
#include "planet-archive/fn/ArchiveNumbers.hpp"
#include "planet-archive/fn/ExactTime.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

namespace derivean::engine::planetArchive {
namespace {

using simulation::time::TimeMode;

constexpr std::array signature{std::byte{'D'}, std::byte{'e'}, std::byte{'R'}, std::byte{'i'},
                               std::byte{'v'}, std::byte{'e'}, std::byte{'a'}, std::byte{'n'}};
// Format version 3 stores Voronoi radial-column planets with fixed-size ExactSeconds (rejects legacy v2 tetrahedral
// files).
constexpr std::uint32_t formatVersion = 3U;
constexpr std::size_t headerBytes = signature.size() + sizeof(std::uint32_t) * 3U + sizeof(std::uint64_t);
constexpr std::size_t checksumBytes = sizeof(std::uint32_t);
constexpr std::size_t metadataBytes = sizeof(std::uint64_t) * 2U + sizeof(std::uint32_t) * 2U + sizeof(double) * 4U;
constexpr std::size_t clockHeaderBytes = sizeof(std::uint8_t) + sizeof(std::uint64_t) * 2U;

// Standard IEEE 802.3 CRC-32 (reflected polynomial 0xEDB88320).
[[nodiscard]] std::uint32_t computeCrc32(std::span<const std::byte> bytes) noexcept {
    std::uint32_t registerValue = 0xFFFFFFFFU;
    for (std::byte current : bytes) {
        registerValue ^= std::to_integer<std::uint32_t>(current);
        for (int bit = 0; bit < 8; ++bit) {
            const std::uint32_t mask = 0U - (registerValue & 1U);
            registerValue = (registerValue >> 1U) ^ (0xEDB88320U & mask);
        }
    }
    return ~registerValue;
}

[[nodiscard]] bool validGraph(GraphSchema graph) noexcept {
    return graph.identity != 0U && graph.version != 0U &&
           (graph.identity != productionGraphSchema.identity || graph == productionGraphSchema);
}

[[nodiscard]] std::expected<std::span<const std::byte>, std::string> takePayload(std::span<const std::byte> bytes,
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
    const std::uint32_t payloadBytes = number::take<std::uint32_t>(envelope);
    if (payloadBytes != envelope.size() - checksumBytes) {
        return std::unexpected("Planet archive length does not match its header");
    }
    auto trailer = envelope.last(checksumBytes);
    if (number::take<std::uint32_t>(trailer) != computeCrc32(bytes.first(bytes.size() - checksumBytes))) {
        return std::unexpected("Planet archive checksum mismatch");
    }
    return envelope.first(payloadBytes);
}

} // namespace

std::expected<std::vector<std::byte>, std::string> encodeArchive(const Archive& archive, GraphSchema graph) try {
    if (!validGraph(graph) || (graph == productionGraphSchema && !archive.continuation.empty())) {
        return std::unexpected("Incompatible planet graph or continuation data");
    }
    if (!archive.matter) {
        return std::unexpected("Planet archive requires committed material fields");
    }
    if (!(archive.metadata.mixingAmplitude >= 0.0 && archive.metadata.mixingAmplitude <= 1.0) ||
        !std::isfinite(archive.metadata.massKilograms) || !(archive.metadata.massKilograms > 0.0)) {
        return std::unexpected("Invalid archived planet metadata");
    }
    if (!simulation::time::validateSampleTime(archive.time)) {
        return std::unexpected("Invalid committed clock mode, step count, step index or exact age");
    }

    std::vector<std::byte> payload;
    number::append(payload, archive.metadata.originRunIdentity);
    number::append(payload, archive.metadata.seed);
    number::append(payload, archive.metadata.initializationVersion);
    number::append(payload, static_cast<std::uint32_t>(archive.metadata.surfaceRefinements));
    number::appendBinary64(payload, archive.metadata.mixingAmplitude);
    number::appendBinary64(payload, archive.metadata.massKilograms);
    number::appendBinary64(payload, archive.metadata.ironMassFraction);
    number::appendBinary64(payload, archive.metadata.potentialTemperatureKelvin);

    payload.push_back(archive.time.mode == TimeMode::DeepTime ? std::byte{0} : std::byte{1});
    number::append(payload, archive.time.step);
    number::append(payload, archive.time.stepCount);
    appendExactTime(payload, archive.time.elapsedSeconds);

    if (auto matterResult = appendArchiveMatter(payload, *archive.matter); !matterResult) {
        return std::unexpected(std::move(matterResult.error()));
    }
    number::append(payload, static_cast<std::uint32_t>(archive.continuation.size()));
    payload.insert(payload.end(), archive.continuation.begin(), archive.continuation.end());

    if (headerBytes + payload.size() + checksumBytes > maximumArchiveBytes) {
        return std::unexpected("Planet archive exceeds maximum size");
    }

    std::vector<std::byte> bytes;
    bytes.reserve(headerBytes + payload.size() + checksumBytes);
    bytes.insert(bytes.end(), signature.begin(), signature.end());
    number::append(bytes, formatVersion);
    number::append(bytes, graph.identity);
    number::append(bytes, graph.version);
    number::append(bytes, static_cast<std::uint32_t>(payload.size()));
    bytes.insert(bytes.end(), payload.begin(), payload.end());
    number::append(bytes, computeCrc32(bytes));
    return bytes;
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

std::expected<Archive, std::string> decodeArchive(std::span<const std::byte> bytes, GraphSchema expectedGraph) try {
    auto payload = takePayload(bytes, expectedGraph);
    if (!payload) {
        return std::unexpected(std::move(payload.error()));
    }
    if (payload->size() < metadataBytes + clockHeaderBytes + exactTimeRecordBytes) {
        return std::unexpected("Truncated planet archive metadata or clock");
    }
    auto cursor = *payload;
    Metadata metadata{};
    metadata.originRunIdentity = number::take<std::uint64_t>(cursor);
    metadata.seed = number::take<std::uint64_t>(cursor);
    metadata.initializationVersion = number::take<std::uint32_t>(cursor);
    metadata.surfaceRefinements = number::take<std::uint32_t>(cursor);
    metadata.mixingAmplitude = number::takeBinary64(cursor);
    metadata.massKilograms = number::takeBinary64(cursor);
    metadata.ironMassFraction = number::takeBinary64(cursor);
    metadata.potentialTemperatureKelvin = number::takeBinary64(cursor);

    const std::uint8_t modeByte = number::take<std::uint8_t>(cursor);
    if (modeByte > 1U) {
        return std::unexpected("Unknown archived clock mode");
    }
    const std::uint64_t step = number::take<std::uint64_t>(cursor);
    const std::uint64_t stepCount = number::take<std::uint64_t>(cursor);
    auto elapsed = takeExactTime(cursor);
    if (!elapsed) {
        return std::unexpected(std::move(elapsed.error()));
    }
    const simulation::time::SampleTime clock{modeByte == 0U ? TimeMode::DeepTime : TimeMode::DayTime, step, stepCount,
                                             *elapsed};
    if (!simulation::time::validateSampleTime(clock)) {
        return std::unexpected("Invalid archived sample clock");
    }

    auto matter = takeArchiveMatter(cursor);
    if (!matter) {
        return std::unexpected(std::move(matter.error()));
    }
    if (cursor.size() < sizeof(std::uint32_t)) {
        return std::unexpected("Truncated continuation header");
    }
    const std::uint32_t continuationLength = number::take<std::uint32_t>(cursor);
    if (cursor.size() != continuationLength) {
        return std::unexpected("Trailing or truncated continuation payload");
    }
    std::vector<std::byte> continuation(cursor.begin(), cursor.end());
    if (expectedGraph == productionGraphSchema && !continuation.empty()) {
        return std::unexpected("Unexpected continuation bytes for production graph");
    }
    return Archive{metadata, std::move(*matter), clock, std::move(continuation)};
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

} // namespace derivean::engine::planetArchive
