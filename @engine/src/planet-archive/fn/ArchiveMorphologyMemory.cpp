#include "planet-archive/fn/ArchiveMorphologyMemory.hpp"

#include "planet-archive/constant/ArchiveLimits.hpp"
#include "planet-archive/fn/ArchiveNumbers.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::planetArchive {
namespace {

constexpr std::uint32_t morphologyRecordSignature = 0x50524F4DU; // "MORP" little-endian
constexpr std::size_t morphologyHeaderBytes = sizeof(std::uint32_t) * 3U + sizeof(std::uint64_t);
constexpr std::size_t columnMorphologyRecordBytes = sizeof(double) * 9U;
constexpr std::size_t edgeMorphologyRecordBytes = sizeof(double) * 4U;

[[nodiscard]] bool isFiniteNonNegative(double value) noexcept {
    return std::isfinite(value) && value >= 0.0;
}

[[nodiscard]] bool isValidColumnRecord(const simulation::crustalTectonics::ColumnMorphologyState& column) noexcept {
    return isFiniteNonNegative(column.cumulativeVolcanicVolumeCubicMeters) &&
           isFiniteNonNegative(column.cumulativeVolcanicDepositMeters) &&
           std::isfinite(column.volcanicVentDirectionUnit.coordinateX) &&
           std::isfinite(column.volcanicVentDirectionUnit.coordinateY) &&
           std::isfinite(column.volcanicVentDirectionUnit.coordinateZ) &&
           isFiniteNonNegative(column.volcanicVentTemperatureKelvin) &&
           isFiniteNonNegative(column.cumulativeThrustUpliftMeters) &&
           isFiniteNonNegative(column.cumulativeRiftSubsidenceMeters) &&
           isFiniteNonNegative(column.accumulatedPlasticStrain);
}

[[nodiscard]] bool isValidEdgeRecord(const simulation::crustalTectonics::EdgeMorphologyState& edge) noexcept {
    return isFiniteNonNegative(edge.cumulativeThrustShorteningMeters) &&
           isFiniteNonNegative(edge.cumulativeRiftExtensionMeters) &&
           isFiniteNonNegative(edge.cumulativeStrikeSlipOffsetMeters) &&
           isFiniteNonNegative(edge.dominantFaultDipRadians);
}

} // namespace

std::expected<std::vector<std::byte>, std::string> encodeMorphologyMemory(
    const simulation::crustalTectonics::PlanetaryMorphologyMemory& memory) try {
    const std::size_t totalBytes = morphologyHeaderBytes + memory.columns.size() * columnMorphologyRecordBytes +
                                   memory.edges.size() * edgeMorphologyRecordBytes;
    if (totalBytes > maximumArchiveBytes) {
        return std::unexpected("Planetary morphology continuation exceeds maximum archive size");
    }

    std::vector<std::byte> bytes;
    bytes.reserve(totalBytes);
    number::append(bytes, morphologyRecordSignature);
    number::append(bytes, memory.revision);
    number::append(bytes, static_cast<std::uint32_t>(memory.columns.size()));
    number::append(bytes, static_cast<std::uint32_t>(memory.edges.size()));

    for (const auto& column : memory.columns) {
        if (!isValidColumnRecord(column)) {
            return std::unexpected("Invalid non-finite or negative column morphology record");
        }
        number::appendBinary64(bytes, column.cumulativeVolcanicVolumeCubicMeters);
        number::appendBinary64(bytes, column.cumulativeVolcanicDepositMeters);
        number::appendVector(bytes, column.volcanicVentDirectionUnit);
        number::appendBinary64(bytes, column.volcanicVentTemperatureKelvin);
        number::appendBinary64(bytes, column.cumulativeThrustUpliftMeters);
        number::appendBinary64(bytes, column.cumulativeRiftSubsidenceMeters);
        number::appendBinary64(bytes, column.accumulatedPlasticStrain);
    }

    for (const auto& edge : memory.edges) {
        if (!isValidEdgeRecord(edge)) {
            return std::unexpected("Invalid non-finite or negative edge morphology record");
        }
        number::appendBinary64(bytes, edge.cumulativeThrustShorteningMeters);
        number::appendBinary64(bytes, edge.cumulativeRiftExtensionMeters);
        number::appendBinary64(bytes, edge.cumulativeStrikeSlipOffsetMeters);
        number::appendBinary64(bytes, edge.dominantFaultDipRadians);
    }

    return bytes;
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

std::expected<simulation::crustalTectonics::PlanetaryMorphologyMemory, std::string> decodeMorphologyMemory(
    std::span<const std::byte> bytes, std::uint32_t expectedColumnCount, std::uint32_t expectedEdgeCount) try {
    if (bytes.size() < morphologyHeaderBytes) {
        return std::unexpected("Truncated planetary morphology continuation header");
    }
    auto cursor = bytes;
    if (number::take<std::uint32_t>(cursor) != morphologyRecordSignature) {
        return std::unexpected("Unknown planetary morphology continuation signature");
    }
    simulation::crustalTectonics::PlanetaryMorphologyMemory memory{};
    memory.revision = number::take<std::uint64_t>(cursor);
    const std::uint32_t columnCount = number::take<std::uint32_t>(cursor);
    const std::uint32_t edgeCount = number::take<std::uint32_t>(cursor);
    if (columnCount != expectedColumnCount || edgeCount != expectedEdgeCount) {
        return std::unexpected("Archived morphology dimensions do not match restored Voronoi sphere grid");
    }

    const std::size_t expectedPayloadBytes = static_cast<std::size_t>(columnCount) * columnMorphologyRecordBytes +
                                             static_cast<std::size_t>(edgeCount) * edgeMorphologyRecordBytes;
    if (cursor.size() != expectedPayloadBytes) {
        return std::unexpected("Archived morphology continuation length does not match record counts");
    }

    memory.columns.resize(columnCount);
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        auto& column = memory.columns[columnIndex];
        column.cumulativeVolcanicVolumeCubicMeters = number::takeBinary64(cursor);
        column.cumulativeVolcanicDepositMeters = number::takeBinary64(cursor);
        column.volcanicVentDirectionUnit = number::takeVector(cursor);
        column.volcanicVentTemperatureKelvin = number::takeBinary64(cursor);
        column.cumulativeThrustUpliftMeters = number::takeBinary64(cursor);
        column.cumulativeRiftSubsidenceMeters = number::takeBinary64(cursor);
        column.accumulatedPlasticStrain = number::takeBinary64(cursor);
        if (!isValidColumnRecord(column)) {
            return std::unexpected("Archived column morphology record contains invalid values");
        }
    }

    memory.edges.resize(edgeCount);
    for (std::uint32_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        auto& edge = memory.edges[edgeIndex];
        edge.cumulativeThrustShorteningMeters = number::takeBinary64(cursor);
        edge.cumulativeRiftExtensionMeters = number::takeBinary64(cursor);
        edge.cumulativeStrikeSlipOffsetMeters = number::takeBinary64(cursor);
        edge.dominantFaultDipRadians = number::takeBinary64(cursor);
        if (!isValidEdgeRecord(edge)) {
            return std::unexpected("Archived edge morphology record contains invalid values");
        }
    }

    return memory;
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

} // namespace derivean::engine::planetArchive
