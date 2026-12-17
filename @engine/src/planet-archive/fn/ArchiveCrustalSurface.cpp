// Cohesive crustal-surface archive codec (~585 lines): canonical single-format serialization of 4-layer stratigraphy,
// cached top-2 display keys, physical state fields, impact crater catalog, "CMSP" multi-species inventories, "CMOB"
// pending unfinished mobile surface-fluid carry-over state, and "CLTH" oceanic lithosphere & trench slab-pull state.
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

constexpr std::uint32_t crustalSurfaceRecordSignature = 0x54535243U;     // "CRST" little-endian
constexpr std::uint32_t multiSpeciesStratigraphySignature = 0x50534D43U; // "CMSP" little-endian
constexpr std::uint32_t pendingMobileFluidSignature = 0x424F4D43U;       // "CMOB" little-endian
constexpr std::uint32_t lithosphereAndSlabPullSignature = 0x48544C43U;   // "CLTH" little-endian
constexpr std::size_t crustalSurfaceHeaderBytes =
    sizeof(std::uint32_t) * 4U + sizeof(std::uint64_t) + sizeof(double) * 3U;
constexpr std::size_t crustalSurfaceBytesPerCell =
    simulation::crustalSurface::crustalStratigraphyLayerCount * (sizeof(float) + sizeof(std::uint8_t) * 3U) +
    sizeof(float) * 8U;
constexpr std::size_t multiSpeciesCellHeaderBytes = sizeof(std::uint32_t) + sizeof(std::uint8_t);
constexpr std::size_t multiSpeciesEntryBytes = sizeof(std::uint8_t) + sizeof(float);
constexpr std::size_t pendingMobileCellHeaderBytes =
    sizeof(std::uint32_t) + sizeof(std::uint8_t) + sizeof(double) * 13U;
constexpr std::size_t pendingMobileSpeciesEntryBytes = sizeof(std::uint8_t) + sizeof(double);

[[nodiscard]] bool hasConsistentMultiSpeciesInventories(
    const simulation::crustalSurface::CrustalSurfaceState& state) noexcept {
    for (std::uint32_t layerIndex = 0U; layerIndex < simulation::crustalSurface::crustalStratigraphyLayerCount;
         ++layerIndex) {
        const auto& inventory = state.layerMultiSpeciesInventories[layerIndex];
        if (inventory.cellIndices.empty()) {
            if (!inventory.entryOffsets.empty() || !inventory.speciesEntries.empty()) {
                return false;
            }
            continue;
        }
        if (inventory.entryOffsets.size() != inventory.cellIndices.size() + 1U ||
            inventory.entryOffsets.front() != 0U || inventory.entryOffsets.back() != inventory.speciesEntries.size()) {
            return false;
        }
        for (std::size_t slot = 0U; slot < inventory.cellIndices.size(); ++slot) {
            const std::uint32_t cellIndex = inventory.cellIndices[slot];
            if (cellIndex >= state.cellCount || (slot > 0U && cellIndex <= inventory.cellIndices[slot - 1U])) {
                return false;
            }
            const std::uint32_t beginOffset = inventory.entryOffsets[slot];
            const std::uint32_t endOffset = inventory.entryOffsets[slot + 1U];
            if (endOffset < beginOffset) {
                return false;
            }
            const std::uint32_t speciesCount = endOffset - beginOffset;
            if (speciesCount < 2U || speciesCount > simulation::crustalSurface::maximumIndexedSpeciesKey) {
                return false;
            }
            for (std::uint32_t entryIndex = beginOffset; entryIndex < endOffset; ++entryIndex) {
                const auto& entry = inventory.speciesEntries[entryIndex];
                if (entry.speciesKey == 0U || !std::isfinite(entry.thicknessMeters) ||
                    !(entry.thicknessMeters > 0.0F) ||
                    (entryIndex > beginOffset &&
                     entry.speciesKey <= inventory.speciesEntries[entryIndex - 1U].speciesKey)) {
                    return false;
                }
            }
        }
    }
    return true;
}

[[nodiscard]] bool isValidPendingMobileFluidCell(const simulation::crustalSurface::PendingMobileSurfaceFluidCell& cell,
                                                 std::uint32_t cellCount) noexcept {
    return cell.cellIndex < cellCount && std::isfinite(cell.thicknessMeters) && cell.thicknessMeters > 0.0 &&
           std::isfinite(cell.temperatureKelvin) && cell.temperatureKelvin > 0.0 &&
           std::isfinite(cell.sourceTemperatureKelvin) && cell.sourceTemperatureKelvin > 0.0 &&
           std::isfinite(cell.remainingSpreadDurationSeconds) && cell.remainingSpreadDurationSeconds > 0.0 &&
           std::isfinite(cell.solidusTemperatureKelvin) && cell.solidusTemperatureKelvin > 0.0 &&
           std::isfinite(cell.liquidusTemperatureKelvin) &&
           cell.liquidusTemperatureKelvin >= cell.solidusTemperatureKelvin &&
           std::isfinite(cell.lockupCrystalFraction) && cell.lockupCrystalFraction > 0.0 &&
           cell.lockupCrystalFraction < 1.0 && std::isfinite(cell.fluidDensityKilogramsPerCubicMeter) &&
           cell.fluidDensityKilogramsPerCubicMeter > 0.0 &&
           std::isfinite(cell.naturalLogLiquidViscosityPascalSeconds) &&
           std::isfinite(cell.specificHeatCapacityJoulesPerKilogramKelvin) &&
           cell.specificHeatCapacityJoulesPerKilogramKelvin > 0.0 &&
           std::isfinite(cell.latentHeatOfFusionJoulesPerKilogram) && cell.latentHeatOfFusionJoulesPerKilogram >= 0.0 &&
           std::isfinite(cell.thermalEmissivity) && cell.thermalEmissivity > 0.0 && cell.thermalEmissivity <= 1.0 &&
           std::isfinite(cell.appliedAiryElevationOffsetMeters);
}

[[nodiscard]] bool hasConsistentPendingMobileFluid(
    const simulation::crustalSurface::CrustalSurfaceState& state) noexcept {
    const auto& pending = state.pendingMobileSurfaceFluid;
    if (pending.cells.empty()) {
        return pending.speciesEntryOffsets.empty() && pending.speciesEntries.empty();
    }
    if (pending.speciesEntryOffsets.size() != pending.cells.size() + 1U || pending.speciesEntryOffsets.front() != 0U ||
        pending.speciesEntryOffsets.back() != pending.speciesEntries.size()) {
        return false;
    }
    for (std::size_t slot = 0U; slot < pending.cells.size(); ++slot) {
        const auto& cell = pending.cells[slot];
        if (!isValidPendingMobileFluidCell(cell, state.cellCount) ||
            (slot > 0U && cell.cellIndex <= pending.cells[slot - 1U].cellIndex)) {
            return false;
        }
        const std::uint32_t beginOffset = pending.speciesEntryOffsets[slot];
        const std::uint32_t endOffset = pending.speciesEntryOffsets[slot + 1U];
        if (endOffset <= beginOffset ||
            (endOffset - beginOffset) > simulation::crustalSurface::maximumIndexedSpeciesKey) {
            return false;
        }
        for (std::uint32_t entryIndex = beginOffset; entryIndex < endOffset; ++entryIndex) {
            const auto& entry = pending.speciesEntries[entryIndex];
            if (entry.speciesKey == 0U || !std::isfinite(entry.thicknessMeters) || !(entry.thicknessMeters > 0.0) ||
                (entryIndex > beginOffset && entry.speciesKey <= pending.speciesEntries[entryIndex - 1U].speciesKey)) {
                return false;
            }
        }
    }
    return true;
}

[[nodiscard]] bool hasConsistentLithosphereAndSlabArrays(
    const simulation::crustalSurface::CrustalSurfaceState& state) noexcept {
    const std::size_t count = state.cellCount;
    const bool allEmpty = state.thermalLithosphereThicknessMeters.empty() &&
                          state.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.empty() &&
                          state.subductedSlabPullDirectionEast.empty() && state.subductedSlabPullDirectionNorth.empty();
    const bool allSized = state.thermalLithosphereThicknessMeters.size() == count &&
                          state.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.size() == count &&
                          state.subductedSlabPullDirectionEast.size() == count &&
                          state.subductedSlabPullDirectionNorth.size() == count;
    return allEmpty || allSized;
}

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
           state.surfaceFluidHeatFluxWattsPerSquareMeter.size() == count &&
           hasConsistentLithosphereAndSlabArrays(state) && hasConsistentMultiSpeciesInventories(state) &&
           hasConsistentPendingMobileFluid(state);
}

[[nodiscard]] std::size_t computePendingMobileFluidArchiveBytes(
    const simulation::crustalSurface::CrustalSurfaceState& state) noexcept {
    const auto& pending = state.pendingMobileSurfaceFluid;
    return sizeof(std::uint32_t) * 2U + pending.cells.size() * pendingMobileCellHeaderBytes +
           pending.speciesEntries.size() * pendingMobileSpeciesEntryBytes;
}

void appendPendingMobileFluid(std::vector<std::byte>& bytes,
                              const simulation::crustalSurface::CrustalSurfaceState& state) {
    const auto& pending = state.pendingMobileSurfaceFluid;
    number::append(bytes, pendingMobileFluidSignature);
    const auto pendingCellCount = static_cast<std::uint32_t>(pending.cells.size());
    number::append(bytes, pendingCellCount);
    for (std::uint32_t slot = 0U; slot < pendingCellCount; ++slot) {
        const auto& cell = pending.cells[slot];
        const std::uint32_t beginOffset = pending.speciesEntryOffsets[slot];
        const std::uint32_t endOffset = pending.speciesEntryOffsets[slot + 1U];
        number::append(bytes, cell.cellIndex);
        number::append(bytes, static_cast<std::uint8_t>(endOffset - beginOffset));
        number::appendBinary64(bytes, cell.thicknessMeters);
        number::appendBinary64(bytes, cell.temperatureKelvin);
        number::appendBinary64(bytes, cell.sourceTemperatureKelvin);
        number::appendBinary64(bytes, cell.remainingSpreadDurationSeconds);
        number::appendBinary64(bytes, cell.solidusTemperatureKelvin);
        number::appendBinary64(bytes, cell.liquidusTemperatureKelvin);
        number::appendBinary64(bytes, cell.lockupCrystalFraction);
        number::appendBinary64(bytes, cell.fluidDensityKilogramsPerCubicMeter);
        number::appendBinary64(bytes, cell.naturalLogLiquidViscosityPascalSeconds);
        number::appendBinary64(bytes, cell.specificHeatCapacityJoulesPerKilogramKelvin);
        number::appendBinary64(bytes, cell.latentHeatOfFusionJoulesPerKilogram);
        number::appendBinary64(bytes, cell.thermalEmissivity);
        number::appendBinary64(bytes, cell.appliedAiryElevationOffsetMeters);
        for (std::uint32_t entryIndex = beginOffset; entryIndex < endOffset; ++entryIndex) {
            const auto& entry = pending.speciesEntries[entryIndex];
            number::append(bytes, entry.speciesKey);
            number::appendBinary64(bytes, entry.thicknessMeters);
        }
    }
}

[[nodiscard]] std::expected<void, std::string> takePendingMobileFluid(
    std::span<const std::byte>& cursor, simulation::crustalSurface::CrustalSurfaceState& stateOut) {
    if (cursor.size() < sizeof(std::uint32_t) * 2U) {
        return std::unexpected("Truncated archived crustal pending mobile fluid header");
    }
    if (number::take<std::uint32_t>(cursor) != pendingMobileFluidSignature) {
        return std::unexpected("Unknown archived crustal pending mobile fluid signature");
    }
    const std::uint32_t pendingCellCount = number::take<std::uint32_t>(cursor);
    if (pendingCellCount > stateOut.cellCount) {
        return std::unexpected("Archived crustal pending mobile fluid cell count exceeds grid size");
    }
    auto& pending = stateOut.pendingMobileSurfaceFluid;
    if (pendingCellCount > 0U) {
        pending.cells.reserve(pendingCellCount);
        pending.speciesEntryOffsets.reserve(static_cast<std::size_t>(pendingCellCount) + 1U);
        for (std::uint32_t slot = 0U; slot < pendingCellCount; ++slot) {
            if (cursor.size() < pendingMobileCellHeaderBytes) {
                return std::unexpected("Truncated archived crustal pending mobile fluid cell record");
            }
            simulation::crustalSurface::PendingMobileSurfaceFluidCell cell{};
            cell.cellIndex = number::take<std::uint32_t>(cursor);
            const std::uint8_t speciesCount = number::take<std::uint8_t>(cursor);
            cell.thicknessMeters = number::takeBinary64(cursor);
            cell.temperatureKelvin = number::takeBinary64(cursor);
            cell.sourceTemperatureKelvin = number::takeBinary64(cursor);
            cell.remainingSpreadDurationSeconds = number::takeBinary64(cursor);
            cell.solidusTemperatureKelvin = number::takeBinary64(cursor);
            cell.liquidusTemperatureKelvin = number::takeBinary64(cursor);
            cell.lockupCrystalFraction = number::takeBinary64(cursor);
            cell.fluidDensityKilogramsPerCubicMeter = number::takeBinary64(cursor);
            cell.naturalLogLiquidViscosityPascalSeconds = number::takeBinary64(cursor);
            cell.specificHeatCapacityJoulesPerKilogramKelvin = number::takeBinary64(cursor);
            cell.latentHeatOfFusionJoulesPerKilogram = number::takeBinary64(cursor);
            cell.thermalEmissivity = number::takeBinary64(cursor);
            cell.appliedAiryElevationOffsetMeters = number::takeBinary64(cursor);
            if (!isValidPendingMobileFluidCell(cell, stateOut.cellCount) ||
                (slot > 0U && cell.cellIndex <= pending.cells.back().cellIndex) || speciesCount == 0U ||
                speciesCount > simulation::crustalSurface::maximumIndexedSpeciesKey) {
                return std::unexpected("Archived crustal pending mobile fluid cell metadata is invalid");
            }
            if (cursor.size() < static_cast<std::size_t>(speciesCount) * pendingMobileSpeciesEntryBytes) {
                return std::unexpected("Truncated archived crustal pending mobile fluid species entries");
            }
            pending.cells.push_back(cell);
            pending.speciesEntryOffsets.push_back(static_cast<std::uint32_t>(pending.speciesEntries.size()));
            std::uint8_t previousKey = 0U;
            for (std::uint8_t index = 0U; index < speciesCount; ++index) {
                const std::uint8_t speciesKey = number::take<std::uint8_t>(cursor);
                const double thicknessMeters = number::takeBinary64(cursor);
                if (speciesKey == 0U || (index > 0U && speciesKey <= previousKey) || !std::isfinite(thicknessMeters) ||
                    !(thicknessMeters > 0.0)) {
                    return std::unexpected(
                        "Archived crustal pending mobile fluid species entry contains invalid key or thickness");
                }
                previousKey = speciesKey;
                pending.speciesEntries.push_back(simulation::crustalSurface::PendingMobileSurfaceFluidSpeciesEntry{
                    .speciesKey = speciesKey,
                    .thicknessMeters = thicknessMeters,
                });
            }
        }
        pending.speciesEntryOffsets.push_back(static_cast<std::uint32_t>(pending.speciesEntries.size()));
    }
    return {};
}

[[nodiscard]] std::size_t computeMultiSpeciesArchiveBytes(
    const simulation::crustalSurface::CrustalSurfaceState& state) noexcept {
    std::size_t totalBytes =
        sizeof(std::uint32_t) + simulation::crustalSurface::crustalStratigraphyLayerCount * sizeof(std::uint32_t);
    for (std::uint32_t layerIndex = 0U; layerIndex < simulation::crustalSurface::crustalStratigraphyLayerCount;
         ++layerIndex) {
        const auto& inventory = state.layerMultiSpeciesInventories[layerIndex];
        totalBytes += inventory.cellIndices.size() * multiSpeciesCellHeaderBytes +
                      inventory.speciesEntries.size() * multiSpeciesEntryBytes;
    }
    return totalBytes;
}

void appendMultiSpeciesInventories(std::vector<std::byte>& bytes,
                                   const simulation::crustalSurface::CrustalSurfaceState& state) {
    number::append(bytes, multiSpeciesStratigraphySignature);
    for (std::uint32_t layerIndex = 0U; layerIndex < simulation::crustalSurface::crustalStratigraphyLayerCount;
         ++layerIndex) {
        const auto& inventory = state.layerMultiSpeciesInventories[layerIndex];
        const auto populatedCount = static_cast<std::uint32_t>(inventory.cellIndices.size());
        number::append(bytes, populatedCount);
        for (std::uint32_t slot = 0U; slot < populatedCount; ++slot) {
            const std::uint32_t beginOffset = inventory.entryOffsets[slot];
            const std::uint32_t endOffset = inventory.entryOffsets[slot + 1U];
            number::append(bytes, inventory.cellIndices[slot]);
            number::append(bytes, static_cast<std::uint8_t>(endOffset - beginOffset));
            for (std::uint32_t entryIndex = beginOffset; entryIndex < endOffset; ++entryIndex) {
                const auto& entry = inventory.speciesEntries[entryIndex];
                number::append(bytes, entry.speciesKey);
                number::appendBinary32(bytes, entry.thicknessMeters);
            }
        }
    }
}

[[nodiscard]] std::expected<void, std::string> takeMultiSpeciesInventories(
    std::span<const std::byte>& cursor, simulation::crustalSurface::CrustalSurfaceState& stateOut) {
    if (cursor.size() < sizeof(std::uint32_t)) {
        return std::unexpected("Truncated archived crustal multi-species stratigraphy header");
    }
    if (number::take<std::uint32_t>(cursor) != multiSpeciesStratigraphySignature) {
        return std::unexpected("Unknown archived crustal multi-species stratigraphy signature");
    }

    for (std::uint32_t layerIndex = 0U; layerIndex < simulation::crustalSurface::crustalStratigraphyLayerCount;
         ++layerIndex) {
        if (cursor.size() < sizeof(std::uint32_t)) {
            return std::unexpected("Truncated archived crustal multi-species layer cell count");
        }
        const std::uint32_t populatedCount = number::take<std::uint32_t>(cursor);
        if (populatedCount > stateOut.cellCount) {
            return std::unexpected("Archived crustal multi-species cell count exceeds grid size");
        }
        auto& inventory = stateOut.layerMultiSpeciesInventories[layerIndex];
        if (populatedCount == 0U) {
            continue;
        }
        inventory.cellIndices.reserve(populatedCount);
        inventory.entryOffsets.reserve(static_cast<std::size_t>(populatedCount) + 1U);
        for (std::uint32_t slot = 0U; slot < populatedCount; ++slot) {
            if (cursor.size() < multiSpeciesCellHeaderBytes) {
                return std::unexpected("Truncated archived crustal multi-species cell entry");
            }
            const std::uint32_t cellIndex = number::take<std::uint32_t>(cursor);
            const std::uint8_t speciesCount = number::take<std::uint8_t>(cursor);
            if (cellIndex >= stateOut.cellCount || (slot > 0U && cellIndex <= inventory.cellIndices.back()) ||
                speciesCount < 2U || speciesCount > simulation::crustalSurface::maximumIndexedSpeciesKey) {
                return std::unexpected("Archived crustal multi-species cell metadata is invalid");
            }
            if (cursor.size() < static_cast<std::size_t>(speciesCount) * multiSpeciesEntryBytes) {
                return std::unexpected("Truncated archived crustal multi-species thickness entries");
            }
            inventory.cellIndices.push_back(cellIndex);
            inventory.entryOffsets.push_back(static_cast<std::uint32_t>(inventory.speciesEntries.size()));
            std::uint8_t previousKey = 0U;
            for (std::uint8_t index = 0U; index < speciesCount; ++index) {
                const std::uint8_t speciesKey = number::take<std::uint8_t>(cursor);
                const float thicknessMeters = number::takeBinary32(cursor);
                if (speciesKey == 0U || (index > 0U && speciesKey <= previousKey) || !std::isfinite(thicknessMeters) ||
                    !(thicknessMeters > 0.0F)) {
                    return std::unexpected("Archived crustal multi-species entry contains invalid key or thickness");
                }
                previousKey = speciesKey;
                inventory.speciesEntries.push_back(simulation::crustalSurface::StratigraphyLayerSpeciesEntry{
                    .speciesKey = speciesKey,
                    .thicknessMeters = thicknessMeters,
                });
            }
        }
        inventory.entryOffsets.push_back(static_cast<std::uint32_t>(inventory.speciesEntries.size()));
    }
    return {};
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

[[nodiscard]] std::size_t computeLithosphereAndSlabArchiveBytes(
    const simulation::crustalSurface::CrustalSurfaceState& state) noexcept {
    const std::size_t payloadCount = state.thermalLithosphereThicknessMeters.size();
    return sizeof(std::uint32_t) * 2U + payloadCount * sizeof(float) * 4U;
}

[[nodiscard]] bool appendLithosphereAndSlabState(std::vector<std::byte>& bytes,
                                                 const simulation::crustalSurface::CrustalSurfaceState& state) {
    number::append(bytes, lithosphereAndSlabPullSignature);
    const auto payloadCount = static_cast<std::uint32_t>(state.thermalLithosphereThicknessMeters.size());
    number::append(bytes, payloadCount);
    if (payloadCount == 0U) {
        return true;
    }
    return appendFiniteFloatArray(bytes, state.thermalLithosphereThicknessMeters) &&
           appendFiniteFloatArray(bytes, state.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter) &&
           appendFiniteFloatArray(bytes, state.subductedSlabPullDirectionEast) &&
           appendFiniteFloatArray(bytes, state.subductedSlabPullDirectionNorth);
}

[[nodiscard]] std::expected<void, std::string> takeLithosphereAndSlabState(
    std::span<const std::byte>& cursor, simulation::crustalSurface::CrustalSurfaceState& stateOut) {
    if (cursor.size() < sizeof(std::uint32_t) * 2U) {
        return std::unexpected("Truncated archived crustal lithosphere and slab-pull header");
    }
    if (number::take<std::uint32_t>(cursor) != lithosphereAndSlabPullSignature) {
        return std::unexpected("Unknown archived crustal lithosphere and slab-pull signature");
    }
    const std::uint32_t payloadCount = number::take<std::uint32_t>(cursor);
    if (payloadCount != 0U && payloadCount != stateOut.cellCount) {
        return std::unexpected("Archived crustal lithosphere and slab-pull count does not match grid size");
    }
    if (payloadCount > 0U) {
        const std::size_t requiredBytes = static_cast<std::size_t>(payloadCount) * sizeof(float) * 4U;
        if (cursor.size() < requiredBytes) {
            return std::unexpected("Truncated archived crustal lithosphere and slab-pull payload");
        }
        if (!takeFiniteFloatArray(cursor, stateOut.thermalLithosphereThicknessMeters, payloadCount) ||
            !takeFiniteFloatArray(cursor, stateOut.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter,
                                  payloadCount) ||
            !takeFiniteFloatArray(cursor, stateOut.subductedSlabPullDirectionEast, payloadCount) ||
            !takeFiniteFloatArray(cursor, stateOut.subductedSlabPullDirectionNorth, payloadCount)) {
            return std::unexpected("Archived crustal lithosphere or slab-pull field contains non-finite values");
        }
    }
    if (!cursor.empty()) {
        return std::unexpected("Unexpected trailing bytes after archived crustal lithosphere and slab-pull state");
    }
    return {};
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
        computeImpactCraterCatalogArchiveBytes(crustalSurface.impactCatalog, crustalSurface.cellCount) +
        computeMultiSpeciesArchiveBytes(crustalSurface) + computePendingMobileFluidArchiveBytes(crustalSurface) +
        computeLithosphereAndSlabArchiveBytes(crustalSurface);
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
    appendMultiSpeciesInventories(bytes, crustalSurface);
    appendPendingMobileFluid(bytes, crustalSurface);
    if (!appendLithosphereAndSlabState(bytes, crustalSurface)) {
        return std::unexpected("Crustal surface lithosphere or slab-pull field contains non-finite values");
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
    if (auto multiSpecies = takeMultiSpeciesInventories(cursor, state); !multiSpecies) {
        return std::unexpected(std::move(multiSpecies.error()));
    }
    if (auto pendingMobile = takePendingMobileFluid(cursor, state); !pendingMobile) {
        return std::unexpected(std::move(pendingMobile.error()));
    }
    if (auto lithosphereAndSlab = takeLithosphereAndSlabState(cursor, state); !lithosphereAndSlab) {
        return std::unexpected(std::move(lithosphereAndSlab.error()));
    }
    return state;
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

} // namespace derivean::engine::planetArchive
