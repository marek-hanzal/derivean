#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/CubeSphereTileProjection.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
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

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <span>

namespace derivean::simulation::crustalImpacts {

// Shoemaker sin^2(15 deg): uniform draws >= mesoscaleGrazingUniformThreshold always have impactAngle >= 15 deg
// (semiMajorFactor == 1.0), deferring std::acos until after distance rejection for 93.3% of slots.
inline constexpr double mesoscaleGrazingUniformThreshold = 0.06698729810778068;

// Material-space search padding factor: 1.02 on undeformed crust, widened to 1.40 on drifted tectonic crust so
// craters remain strictly inside the 3x3 cube-sphere stencil while tapering C^2 smoothly across [1.08, 1.40] * R_outer.
inline constexpr double mesoscaleUndeformedChordPaddingFactor = 1.02;
inline constexpr double mesoscaleDriftedChordPaddingFactor = 1.40;
inline constexpr double mesoscaleDriftedFadeStartPaddingFactor = 1.08;

[[nodiscard]] inline double resolveMesoscaleChordPaddingFactor(bool hasAnyMaterialOriginDrift) noexcept {
    return hasAnyMaterialOriginDrift ? mesoscaleDriftedChordPaddingFactor : mesoscaleUndeformedChordPaddingFactor;
}

// Smooth C^2 outer material-chord fade weight strictly contained inside the 3x3 cube-sphere stencil on drifted crust;
// returns exact 1.0 inside [0, 1.08 * R_outer] (leaving rigid/undeformed craters 100% unchanged) and 0.0 at cutoff.
[[nodiscard]] inline double evaluateMesoscaleMaterialChordEnvelopeWeight(double materialChordSquared,
                                                                         double pointMaximumMaterialChord,
                                                                         std::uint32_t gridResolution,
                                                                         bool hasAnyMaterialOriginDrift) noexcept {
    if (!hasAnyMaterialOriginDrift) {
        return materialChordSquared < pointMaximumMaterialChord * pointMaximumMaterialChord ? 1.0 : 0.0;
    }
    const double maximumStencilChord = 0.92 / static_cast<double>(std::max(gridResolution, 1U));
    const double effectiveCutoffChord = std::min(pointMaximumMaterialChord, maximumStencilChord);
    if (!(effectiveCutoffChord > 0.0) || !(materialChordSquared < effectiveCutoffChord * effectiveCutoffChord)) {
        return 0.0;
    }
    const double fadeStartChord =
        effectiveCutoffChord * (mesoscaleDriftedFadeStartPaddingFactor / mesoscaleDriftedChordPaddingFactor);
    if (materialChordSquared <= fadeStartChord * fadeStartChord) {
        return 1.0;
    }
    const double materialChord = std::sqrt(materialChordSquared);
    const double fadeFraction = (materialChord - fadeStartChord) / (effectiveCutoffChord - fadeStartChord);
    return evaluateQuinticTaper(fadeFraction);
}

// Continuous hint-invariant Delaunay triangle support & Cauchy-Green tectonic coherence weight shared by direct and
// hoisted mesoscale evaluators: returns exact 1.0 on undeformed uniform crust, tapers smoothly to 0.0 before leaving
// any supporting generation/fluence-bin triangle, and erases craters across sheared/folded tectonic belts.
[[nodiscard]] double evaluateMesoscaleTriangleCoherenceWeight(
    const ImpactCraterCatalog& catalog, const ImpactCraterSpatialIndex& spatialIndex,
    const std::array<std::uint32_t, 3U>& vertexCells, const std::array<double, 3U>& canonicalWeights,
    std::uint32_t generationIdentifier, std::uint32_t bandIndex, double arrivalFluence, double saturationFluence,
    std::uint64_t fluenceBinIndex) noexcept;

// Fast per-generation check on an already-canonicalized enclosing Delaunay triangle: returns true iff at least one
// active vertex matches generationIdentifier with positive tectonic rigid coherence.
[[nodiscard]] bool hasCoherentTriangleGenerationSupport(const ImpactCraterCatalog& catalog,
                                                        const ImpactCraterSpatialIndex& spatialIndex,
                                                        const std::array<std::uint32_t, 3U>& vertexCells,
                                                        const std::array<double, 3U>& canonicalWeights,
                                                        std::uint32_t generationIdentifier) noexcept;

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
