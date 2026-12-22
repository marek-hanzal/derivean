#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/CubeSphereTileProjection.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/schema/MesoscaleBandTileMetrics.hpp"
#include "crustal-impacts/schema/MesoscaleTileCandidateGeometry.hpp"
#include "crustal-impacts/schema/PreparedObliqueCraterGeometry.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>

namespace derivean::simulation::crustalImpacts {

// Shoemaker sin^2(15 deg): uniform draws >= mesoscaleGrazingUniformThreshold always have impactAngle >= 15 deg
// (semiMajorFactor == 1.0), deferring std::acos until after distance rejection for 93.3% of slots.
inline constexpr double mesoscaleGrazingUniformThreshold = 0.06698729810778068;

[[nodiscard]] MesoscaleBandTileMetrics computeMesoscaleBandTileMetrics(std::uint32_t bandIndex,
                                                                       std::uint32_t gridResolution,
                                                                       double planetRadiusMeters,
                                                                       double chordPaddingFactor) noexcept;

[[nodiscard]] inline std::uint64_t computeMesoscaleTileKeySeed(std::uint64_t generationSeed, std::uint32_t bandIndex,
                                                               const CubeSphereTileKey& tile) noexcept {
    return generationSeed ^ (static_cast<std::uint64_t>(bandIndex + 1U) * 0x9E3779B97F4A7C15ULL) ^
           (static_cast<std::uint64_t>(tile.faceIndex) << 48U) ^ (static_cast<std::uint64_t>(tile.tileX) << 24U) ^
           static_cast<std::uint64_t>(tile.tileY);
}

[[nodiscard]] inline bool passesSameFaceTileBoundingBox(double queryScaledU, double queryScaledV, std::uint32_t tileX,
                                                        std::uint32_t tileY,
                                                        double bandMaximumTileSpanSquared) noexcept {
    const double tileMinimumU = static_cast<double>(tileX);
    const double tileMinimumV = static_cast<double>(tileY);
    double closestDeltaU = 0.0;
    if (queryScaledU < tileMinimumU) {
        closestDeltaU = tileMinimumU - queryScaledU;
    } else if (queryScaledU > tileMinimumU + 1.0) {
        closestDeltaU = queryScaledU - (tileMinimumU + 1.0);
    }
    double closestDeltaV = 0.0;
    if (queryScaledV < tileMinimumV) {
        closestDeltaV = tileMinimumV - queryScaledV;
    } else if (queryScaledV > tileMinimumV + 1.0) {
        closestDeltaV = queryScaledV - (tileMinimumV + 1.0);
    }
    return closestDeltaU * closestDeltaU + closestDeltaV * closestDeltaV < bandMaximumTileSpanSquared;
}

template <typename SlotCallback>
inline void forEachActiveMesoscaleTileSlot(const CubeSphereTileKey& tile, std::uint64_t generationSeed,
                                           std::uint32_t bandIndex, std::span<const std::uint64_t> activeFluenceBins,
                                           double saturationFluence, double maximumFluence, SlotCallback&& callback) {
    const std::uint64_t tileKeySeed = computeMesoscaleTileKeySeed(generationSeed, bandIndex, tile);
    const std::uint32_t slotsPerBin =
        bandIndex < mesoscaleBandCount ? mesoscaleBandSlotsPerFluenceBin[bandIndex] : mesoscaleSlotsPerFluenceBin;
    for (const std::uint64_t binIndex : activeFluenceBins) {
        const std::uint64_t binTileSeed = tileKeySeed ^ (binIndex * 0x94D049BB133111EBULL);
        for (std::uint32_t slotIndex = 0U; slotIndex < slotsPerBin; ++slotIndex) {
            const std::uint64_t hashZero =
                advanceDeterministicImpactHash(binTileSeed ^ (slotIndex * 0xD1B54A32D192ED03ULL));
            const double arrivalFluence =
                (static_cast<double>(binIndex) + hashToUnitOpenClosedDouble(hashZero)) * saturationFluence;
            if (arrivalFluence >= maximumFluence) {
                continue;
            }
            const std::uint64_t hashFirst = advanceDeterministicImpactHash(hashZero);
            const std::uint64_t hashSecond = advanceDeterministicImpactHash(hashFirst);
            const std::uint64_t hashThird = advanceDeterministicImpactHash(hashSecond);
            const double craterScaledU = static_cast<double>(tile.tileX) + hashToUnitOpenClosedDouble(hashSecond);
            const double craterScaledV = static_cast<double>(tile.tileY) + hashToUnitOpenClosedDouble(hashThird);
            callback(binIndex, arrivalFluence, hashFirst, hashThird, craterScaledU, craterScaledV);
        }
    }
}

[[nodiscard]] bool tryEvaluateMesoscaleTileSlotCandidate(
    const CubeSphereTileKey& tile, const MesoscaleBandTileMetrics& metrics,
    const core::Vector3Double& anchorMaterialDirection, double materialRadiusPaddingMeters,
    double inversePlanetRadiusMeters, double chordPaddingFactor, bool applySameFaceTileCull, double tileDistanceSquared,
    std::uint64_t hashFirst, std::uint64_t hashThird, double craterScaledU, double craterScaledV,
    MesoscaleTileCandidateGeometry& candidateOut) noexcept;

[[nodiscard]] bool trySynthesizePreparedMesoscaleCrater(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& craterMaterialCenter,
    const core::Vector3Double& craterWorldCenter, std::uint32_t generationIdentifier, std::uint32_t hintCellIndex,
    double arrivalFluence, double saturationFluence, std::uint64_t hashFourth, double diameterMeters,
    double impactAngleRadians, double gravityMetersPerSecondSquared, ImpactCraterRecord& synthesizedOut,
    PreparedObliqueCraterGeometry& geometryOut, double& burialFillMetersOut,
    std::uint32_t bandIndex = mesoscaleBandCount) noexcept;

} // namespace derivean::simulation::crustalImpacts
