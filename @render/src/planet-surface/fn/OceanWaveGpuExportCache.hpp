#pragma once

#include "column-hydrosphere/fn/ExportOceanWaveGpuField.hpp"
#include "column-hydrosphere/schema/DispersiveOceanWaveEvaluation.hpp"
#include "column-hydrosphere/schema/OceanWaveGpuFieldSnapshot.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world::detail {

struct CachedOceanWaveExportKey {
    std::uint64_t planetSeed = 0U;
    double directionX = 0.0;
    double directionY = 0.0;
    double directionZ = 0.0;
    double planetRadiusMeters = 0.0;
    double gravityMetersPerSecondSquared = 0.0;
    double localWaterDepthMeters = 0.0;
    double significantWaveHeightMeters = 0.0;
    double peakWavePeriodSeconds = 0.0;
    double windDirectionX = 0.0;
    double windDirectionY = 0.0;
    double windDirectionZ = 0.0;
    double elapsedSeconds = 0.0;
    double seaIceConcentrationFraction = 0.0;
    double seaIceThicknessMeters = 0.0;
    double marginalIcePenetrationMeters = 0.0;
    double filterWidthMeters = 0.0;
    double floatingFloeDiameterMeters = 0.0;
    bool suppressResolvedSwellScale = false;
    [[nodiscard]] bool operator==(const CachedOceanWaveExportKey&) const noexcept = default;
};

struct CachedOceanWaveExportEntry {
    bool populated = false;
    CachedOceanWaveExportKey key{};
    simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot snapshot{};
};

// Skips redundant 64x64 IFFT blending and 32,768 half-float texel encodings when (seaState, elapsedSeconds) match.
[[nodiscard]] inline const simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot& resolveCachedOceanWaveGpuSnapshot(
    const simulation::columnHydrosphere::DispersiveOceanWaveQuery& query) noexcept {
    const CachedOceanWaveExportKey key{
        query.planetSeed,
        query.surfaceDirectionUnit.coordinateX,
        query.surfaceDirectionUnit.coordinateY,
        query.surfaceDirectionUnit.coordinateZ,
        query.planetRadiusMeters,
        query.surfaceGravityMetersPerSecondSquared,
        query.localWaterDepthMeters,
        query.significantWaveHeightMeters,
        query.peakWavePeriodSeconds,
        query.dominantWaveDirectionUnit.coordinateX,
        query.dominantWaveDirectionUnit.coordinateY,
        query.dominantWaveDirectionUnit.coordinateZ,
        query.elapsedSeconds,
        query.seaIceConcentrationFraction,
        query.seaIceThicknessMeters,
        query.marginalIcePenetrationMeters,
        query.filterWidthMeters,
        query.floatingFloeDiameterMeters,
        query.suppressResolvedSwellScale,
    };
    constexpr std::size_t exportCacheCapacity = 4U;
    thread_local std::array<CachedOceanWaveExportEntry, exportCacheCapacity> exportCache{};
    thread_local std::size_t nextEvictionSlot = 0U;
    for (const auto& entry : exportCache) {
        if (entry.populated && entry.key == key) {
            return entry.snapshot;
        }
    }
    auto& target = exportCache[nextEvictionSlot];
    nextEvictionSlot = (nextEvictionSlot + 1U) % exportCacheCapacity;
    target.snapshot = simulation::columnHydrosphere::exportOceanWaveGpuFieldSnapshot(query);
    target.key = key;
    target.populated = true;
    return target.snapshot;
}

inline void copyOceanWaveSnapshotMetadata(
    const simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot& source,
    simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot& destination) noexcept {
    destination.active = source.active;
    destination.planetSeed = source.planetSeed;
    destination.dominantFaceIndex = source.dominantFaceIndex;
    destination.faceNormalWorldUnit = source.faceNormalWorldUnit;
    destination.faceHorizontalTangentWorldUnit = source.faceHorizontalTangentWorldUnit;
    destination.faceVerticalTangentWorldUnit = source.faceVerticalTangentWorldUnit;
    destination.dominantWindDirectionWorldUnit = source.dominantWindDirectionWorldUnit;
    destination.stereographicScaledRadiusMeters = source.stereographicScaledRadiusMeters;
    destination.swellPatchLengthMeters = source.swellPatchLengthMeters;
    destination.chopPatchLengthMeters = source.chopPatchLengthMeters;
    destination.swellRootVarianceMeters = source.swellRootVarianceMeters;
    destination.chopRootVarianceMeters = source.chopRootVarianceMeters;
    destination.boundedStokesSteepnessCoefficient = source.boundedStokesSteepnessCoefficient;
    destination.significantWaveHeightMeters = source.significantWaveHeightMeters;
    destination.capillaryRippleSlopeScale = source.capillaryRippleSlopeScale;
    destination.swellSlopeVariance = source.swellSlopeVariance;
    destination.chopSlopeVariance = source.chopSlopeVariance;
    destination.dominantWindAngleRadians = source.dominantWindAngleRadians;
    destination.peakWavenumberRadiansPerMeter = source.peakWavenumberRadiansPerMeter;
    destination.seaIceWaveDampingFactor = source.seaIceWaveDampingFactor;
    destination.elapsedSeconds = source.elapsedSeconds;
}

} // namespace derivean::render::world::detail
