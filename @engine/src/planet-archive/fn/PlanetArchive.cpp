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

// Portable Slicing-by-8 lookup tables for IEEE 802.3 CRC-32 (reflected polynomial 0xEDB88320).
consteval std::array<std::array<std::uint32_t, 256U>, 8U> buildSlicingByEightCrc32Tables() noexcept {
    std::array<std::array<std::uint32_t, 256U>, 8U> tables{};
    for (std::uint32_t byteValue = 0U; byteValue < 256U; ++byteValue) {
        std::uint32_t registerValue = byteValue;
        for (int bit = 0; bit < 8; ++bit) {
            const std::uint32_t mask = 0U - (registerValue & 1U);
            registerValue = (registerValue >> 1U) ^ (0xEDB88320U & mask);
        }
        tables[0U][byteValue] = registerValue;
    }
    for (std::size_t slice = 1U; slice < 8U; ++slice) {
        for (std::size_t byteValue = 0U; byteValue < 256U; ++byteValue) {
            const std::uint32_t previous = tables[slice - 1U][byteValue];
            tables[slice][byteValue] = (previous >> 8U) ^ tables[0U][previous & 0xFFU];
        }
    }
    return tables;
}

constexpr auto crc32SlicingTables = buildSlicingByEightCrc32Tables();

// Standard IEEE 802.3 CRC-32 (reflected polynomial 0xEDB88320), bit-identical to bit-by-bit evaluation.
[[nodiscard]] std::uint32_t computeCrc32(std::span<const std::byte> bytes) noexcept {
    std::uint32_t registerValue = 0xFFFFFFFFU;
    const std::byte* cursor = bytes.data();
    std::size_t remainingBytes = bytes.size();
    while (remainingBytes >= 8U) {
        const std::uint32_t lowWord =
            std::to_integer<std::uint32_t>(cursor[0]) | (std::to_integer<std::uint32_t>(cursor[1]) << 8U) |
            (std::to_integer<std::uint32_t>(cursor[2]) << 16U) | (std::to_integer<std::uint32_t>(cursor[3]) << 24U);
        const std::uint32_t highWord =
            std::to_integer<std::uint32_t>(cursor[4]) | (std::to_integer<std::uint32_t>(cursor[5]) << 8U) |
            (std::to_integer<std::uint32_t>(cursor[6]) << 16U) | (std::to_integer<std::uint32_t>(cursor[7]) << 24U);
        const std::uint32_t mixedLow = registerValue ^ lowWord;
        registerValue =
            crc32SlicingTables[7U][mixedLow & 0xFFU] ^ crc32SlicingTables[6U][(mixedLow >> 8U) & 0xFFU] ^
            crc32SlicingTables[5U][(mixedLow >> 16U) & 0xFFU] ^ crc32SlicingTables[4U][(mixedLow >> 24U) & 0xFFU] ^
            crc32SlicingTables[3U][highWord & 0xFFU] ^ crc32SlicingTables[2U][(highWord >> 8U) & 0xFFU] ^
            crc32SlicingTables[1U][(highWord >> 16U) & 0xFFU] ^ crc32SlicingTables[0U][(highWord >> 24U) & 0xFFU];
        cursor += 8U;
        remainingBytes -= 8U;
    }
    while (remainingBytes > 0U) {
        const std::uint32_t byteValue = std::to_integer<std::uint32_t>(*cursor++);
        registerValue = (registerValue >> 8U) ^ crc32SlicingTables[0U][(registerValue ^ byteValue) & 0xFFU];
        --remainingBytes;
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
    if (!validGraph(graph)) {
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

    constexpr std::size_t matterHeaderBytes = sizeof(std::uint64_t) + sizeof(std::uint32_t) * 4U + sizeof(double) * 2U;
    constexpr std::size_t cellRecordBytes = sizeof(double) * 6U + sizeof(std::uint32_t);
    constexpr std::size_t componentRecordBytes = sizeof(std::uint32_t) + sizeof(double);
    const std::size_t estimatedMatterBytes = matterHeaderBytes +
                                             archive.matter->internalEnergyJoules.size() * cellRecordBytes +
                                             archive.matter->components.size() * componentRecordBytes;
    const std::size_t estimatedTotalBytes = headerBytes + metadataBytes + clockHeaderBytes + exactTimeRecordBytes +
                                            estimatedMatterBytes + sizeof(std::uint32_t) + archive.continuation.size() +
                                            checksumBytes;

    std::vector<std::byte> bytes;
    if (estimatedTotalBytes <= maximumArchiveBytes) {
        bytes.reserve(estimatedTotalBytes);
    }
    bytes.insert(bytes.end(), signature.begin(), signature.end());
    number::append(bytes, formatVersion);
    number::append(bytes, graph.identity);
    number::append(bytes, graph.version);
    const std::size_t payloadLengthOffset = bytes.size();
    number::append(bytes, std::uint32_t{0U});

    number::append(bytes, archive.metadata.originRunIdentity);
    number::append(bytes, archive.metadata.seed);
    number::append(bytes, archive.metadata.initializationVersion);
    number::append(bytes, static_cast<std::uint32_t>(archive.metadata.surfaceRefinements));
    number::appendBinary64(bytes, archive.metadata.mixingAmplitude);
    number::appendBinary64(bytes, archive.metadata.massKilograms);
    number::appendBinary64(bytes, archive.metadata.ironMassFraction);
    number::appendBinary64(bytes, archive.metadata.potentialTemperatureKelvin);

    bytes.push_back(archive.time.mode == TimeMode::DeepTime ? std::byte{0} : std::byte{1});
    number::append(bytes, archive.time.step);
    number::append(bytes, archive.time.stepCount);
    appendExactTime(bytes, archive.time.elapsedSeconds);

    if (auto matterResult = appendArchiveMatter(bytes, *archive.matter); !matterResult) {
        return std::unexpected(std::move(matterResult.error()));
    }
    number::append(bytes, static_cast<std::uint32_t>(archive.continuation.size()));
    bytes.insert(bytes.end(), archive.continuation.begin(), archive.continuation.end());

    if (bytes.size() + checksumBytes > maximumArchiveBytes) {
        return std::unexpected("Planet archive exceeds maximum size");
    }

    const std::uint32_t payloadSize = static_cast<std::uint32_t>(bytes.size() - headerBytes);
    for (std::size_t byteIndex = 0U; byteIndex < sizeof(std::uint32_t); ++byteIndex) {
        bytes[payloadLengthOffset + byteIndex] = static_cast<std::byte>((payloadSize >> (byteIndex * 8U)) & 0xFFU);
    }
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
    return Archive{metadata, std::move(*matter), clock, std::move(continuation)};
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

} // namespace derivean::engine::planetArchive
