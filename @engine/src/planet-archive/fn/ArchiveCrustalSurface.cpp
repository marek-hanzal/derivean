#include "planet-archive/fn/ArchiveCrustalSurface.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "planet-archive/constant/ArchiveLimits.hpp"
#include "planet-archive/fn/ArchiveImpactCatalog.hpp"
#include "planet-archive/fn/ArchiveNumbers.hpp"
#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::planetArchive {
namespace {

constexpr std::uint32_t crustalSurfaceRecordSignature = 0x54535243U; // "CRST" little-endian
constexpr std::size_t crustalSurfaceHeaderBytes =
    sizeof(std::uint32_t) * 4U + sizeof(std::uint64_t) + sizeof(double) * 3U;
constexpr std::size_t crustalSurfaceBytesPerCell =
    simulation::crustalSurface::crustalStratigraphyLayerCount * (sizeof(float) + sizeof(std::uint8_t) * 3U) +
    sizeof(float) * 8U;

[[nodiscard]] bool hasConsistentCellArrays(const simulation::crustalSurface::CrustalSurfaceState& state) noexcept {
    const std::size_t count = state.cellCount;
    for (std::uint32_t layerIndex = 0U; layerIndex < simulation::crustalSurface::crustalStratigraphyLayerCount;
         ++layerIndex) {
        if (state.layerThicknessMeters[layerIndex].size() != count ||
            state.layerPrimarySpeciesKeys[layerIndex].size() != count ||
            state.layerSecondarySpeciesKeys[layerIndex].size() != count ||
            state.layerSecondaryFractionBytes[layerIndex].size() != count) {
            return false;
        }
    }
    return state.surfaceElevationMeters.size() == count && state.plateVelocityEastMetersPerSecond.size() == count &&
           state.plateVelocityNorthMetersPerSecond.size() == count && state.plasticDamage.size() == count &&
           state.strainRateInvariantPerSecond.size() == count && state.surfaceSkinTemperatureKelvin.size() == count &&
           state.emplacedSurfaceFluidThicknessMeters.size() == count &&
           state.surfaceFluidHeatFluxWattsPerSquareMeter.size() == count;
}

[[nodiscard]] bool appendFiniteFloatArray(std::vector<std::byte>& bytes, std::span<const float> values) {
    for (float value : values) {
        if (!std::isfinite(value)) {
            return false;
        }
        number::appendBinary32(bytes, value);
    }
    return true;
}

[[nodiscard]] bool takeFiniteFloatArray(std::span<const std::byte>& cursor, std::vector<float>& output,
                                        std::uint32_t count) {
    output.resize(count);
    for (std::uint32_t index = 0U; index < count; ++index) {
        const float value = number::takeBinary32(cursor);
        if (!std::isfinite(value)) {
            return false;
        }
        output[index] = value;
    }
    return true;
}

void appendByteArray(std::vector<std::byte>& bytes, std::span<const std::uint8_t> values) {
    for (std::uint8_t value : values) {
        number::append(bytes, value);
    }
}

void takeByteArray(std::span<const std::byte>& cursor, std::vector<std::uint8_t>& output, std::uint32_t count) {
    output.resize(count);
    for (std::uint32_t index = 0U; index < count; ++index) {
        output[index] = number::take<std::uint8_t>(cursor);
    }
}

} // namespace

std::expected<std::vector<std::byte>, std::string> encodeCrustalSurfaceState(
    const simulation::crustalSurface::CrustalSurfaceState& crustalSurface) try {
    if (!hasConsistentCellArrays(crustalSurface) || !std::isfinite(crustalSurface.planetRadiusMeters) ||
        !std::isfinite(crustalSurface.platenessMetric) || !std::isfinite(crustalSurface.rigidInteriorAreaFraction)) {
        return std::unexpected("Crustal surface state contains inconsistent dimensions or non-finite values");
    }
    const std::size_t totalBytes =
        crustalSurfaceHeaderBytes + static_cast<std::size_t>(crustalSurface.cellCount) * crustalSurfaceBytesPerCell +
        computeImpactCraterCatalogArchiveBytes(crustalSurface.impactCatalog, crustalSurface.cellCount);
    if (totalBytes > maximumArchiveBytes) {
        return std::unexpected("Crustal surface continuation exceeds maximum archive size");
    }

    std::vector<std::byte> bytes;
    bytes.reserve(totalBytes);
    number::append(bytes, crustalSurfaceRecordSignature);
    number::append(bytes, crustalSurface.subdivisionLevel);
    number::append(bytes, crustalSurface.mantleSubdivisionLevel);
    number::append(bytes, crustalSurface.cellCount);
    number::append(bytes, crustalSurface.revision);
    number::appendBinary64(bytes, crustalSurface.planetRadiusMeters);
    number::appendBinary64(bytes, crustalSurface.platenessMetric);
    number::appendBinary64(bytes, crustalSurface.rigidInteriorAreaFraction);

    for (std::uint32_t layerIndex = 0U; layerIndex < simulation::crustalSurface::crustalStratigraphyLayerCount;
         ++layerIndex) {
        if (!appendFiniteFloatArray(bytes, crustalSurface.layerThicknessMeters[layerIndex])) {
            return std::unexpected("Crustal surface layer thickness contains non-finite values");
        }
        appendByteArray(bytes, crustalSurface.layerPrimarySpeciesKeys[layerIndex]);
        appendByteArray(bytes, crustalSurface.layerSecondarySpeciesKeys[layerIndex]);
        appendByteArray(bytes, crustalSurface.layerSecondaryFractionBytes[layerIndex]);
    }
    if (!appendFiniteFloatArray(bytes, crustalSurface.surfaceElevationMeters) ||
        !appendFiniteFloatArray(bytes, crustalSurface.plateVelocityEastMetersPerSecond) ||
        !appendFiniteFloatArray(bytes, crustalSurface.plateVelocityNorthMetersPerSecond) ||
        !appendFiniteFloatArray(bytes, crustalSurface.plasticDamage) ||
        !appendFiniteFloatArray(bytes, crustalSurface.strainRateInvariantPerSecond) ||
        !appendFiniteFloatArray(bytes, crustalSurface.surfaceSkinTemperatureKelvin) ||
        !appendFiniteFloatArray(bytes, crustalSurface.emplacedSurfaceFluidThicknessMeters) ||
        !appendFiniteFloatArray(bytes, crustalSurface.surfaceFluidHeatFluxWattsPerSquareMeter)) {
        return std::unexpected("Crustal surface state field contains non-finite values");
    }
    if (auto impactEncoded = appendImpactCraterCatalog(bytes, crustalSurface.impactCatalog, crustalSurface.cellCount);
        !impactEncoded) {
        return std::unexpected(std::move(impactEncoded.error()));
    }
    return bytes;
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

std::expected<simulation::crustalSurface::CrustalSurfaceState, std::string> decodeCrustalSurfaceState(
    std::span<const std::byte> bytes, std::uint32_t expectedMantleSubdivisionLevel) try {
    if (bytes.size() < crustalSurfaceHeaderBytes) {
        return std::unexpected("Truncated crustal surface continuation header");
    }
    auto cursor = bytes;
    if (number::take<std::uint32_t>(cursor) != crustalSurfaceRecordSignature) {
        return std::unexpected("Unknown crustal surface continuation signature");
    }

    simulation::crustalSurface::CrustalSurfaceState state{};
    state.subdivisionLevel = number::take<std::uint32_t>(cursor);
    state.mantleSubdivisionLevel = number::take<std::uint32_t>(cursor);
    state.cellCount = number::take<std::uint32_t>(cursor);
    state.revision = number::take<std::uint64_t>(cursor);
    state.planetRadiusMeters = number::takeBinary64(cursor);
    state.platenessMetric = number::takeBinary64(cursor);
    state.rigidInteriorAreaFraction = number::takeBinary64(cursor);

    const std::uint32_t expectedSurfaceLevel =
        simulation::crustalSurface::computeCrustalSurfaceSubdivisionLevel(expectedMantleSubdivisionLevel);
    const std::uint32_t expectedCellCount = world::voronoiSphere::computeIcosahedralCellCount(expectedSurfaceLevel);
    if (state.mantleSubdivisionLevel != expectedMantleSubdivisionLevel ||
        state.subdivisionLevel != expectedSurfaceLevel || state.cellCount != expectedCellCount) {
        return std::unexpected("Archived crustal surface grid dimensions do not match restored planet");
    }
    if (!std::isfinite(state.planetRadiusMeters) || !(state.planetRadiusMeters > 0.0) ||
        !std::isfinite(state.platenessMetric) || !std::isfinite(state.rigidInteriorAreaFraction)) {
        return std::unexpected("Archived crustal surface header contains non-finite values");
    }

    const std::size_t expectedCellPayloadBytes = static_cast<std::size_t>(state.cellCount) * crustalSurfaceBytesPerCell;
    if (cursor.size() < expectedCellPayloadBytes) {
        return std::unexpected("Archived crustal surface payload length does not match cell count");
    }

    for (std::uint32_t layerIndex = 0U; layerIndex < simulation::crustalSurface::crustalStratigraphyLayerCount;
         ++layerIndex) {
        if (!takeFiniteFloatArray(cursor, state.layerThicknessMeters[layerIndex], state.cellCount)) {
            return std::unexpected("Archived crustal layer thickness contains non-finite values");
        }
        takeByteArray(cursor, state.layerPrimarySpeciesKeys[layerIndex], state.cellCount);
        takeByteArray(cursor, state.layerSecondarySpeciesKeys[layerIndex], state.cellCount);
        takeByteArray(cursor, state.layerSecondaryFractionBytes[layerIndex], state.cellCount);
    }
    if (!takeFiniteFloatArray(cursor, state.surfaceElevationMeters, state.cellCount) ||
        !takeFiniteFloatArray(cursor, state.plateVelocityEastMetersPerSecond, state.cellCount) ||
        !takeFiniteFloatArray(cursor, state.plateVelocityNorthMetersPerSecond, state.cellCount) ||
        !takeFiniteFloatArray(cursor, state.plasticDamage, state.cellCount) ||
        !takeFiniteFloatArray(cursor, state.strainRateInvariantPerSecond, state.cellCount) ||
        !takeFiniteFloatArray(cursor, state.surfaceSkinTemperatureKelvin, state.cellCount) ||
        !takeFiniteFloatArray(cursor, state.emplacedSurfaceFluidThicknessMeters, state.cellCount) ||
        !takeFiniteFloatArray(cursor, state.surfaceFluidHeatFluxWattsPerSquareMeter, state.cellCount)) {
        return std::unexpected("Archived crustal surface fields contain non-finite values");
    }
    auto decodedImpacts = takeImpactCraterCatalog(cursor, state.cellCount);
    if (!decodedImpacts) {
        return std::unexpected(std::move(decodedImpacts.error()));
    }
    state.impactCatalog = std::move(*decodedImpacts);
    return state;
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

} // namespace derivean::engine::planetArchive
