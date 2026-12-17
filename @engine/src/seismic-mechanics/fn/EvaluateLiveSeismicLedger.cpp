#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"

#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <cmath>

namespace derivean::engine::seismicMechanics {
namespace {

[[nodiscard]] const RockfallCarvedVoxelColumn* findRockfallCarvedColumn(const PersistentRockfallCarveEdit& carve,
                                                                        std::int32_t cellX,
                                                                        std::int32_t cellY) noexcept {
    const std::size_t slotCount = carve.cellHashSlots.size();
    if (slotCount == 0U || (slotCount & (slotCount - 1U)) != 0U) {
        return nullptr;
    }
    const std::size_t slotMask = slotCount - 1U;
    std::size_t slotIndex = static_cast<std::size_t>(surfaceBolides::hashDepositedVoxelCoordinateKey(
                                surfaceBolides::packDepositedVoxelCoordinateKey(cellX, cellY))) &
                            slotMask;
    for (std::size_t probe = 0U; probe < slotCount; ++probe) {
        const std::uint32_t columnIndex = carve.cellHashSlots[slotIndex];
        if (columnIndex == surfaceBolides::invalidDepositedVoxelColumnIndex) {
            return nullptr;
        }
        const auto& column = carve.columns[columnIndex];
        if (column.cellX == cellX && column.cellY == cellY) {
            return &column;
        }
        slotIndex = (slotIndex + 1U) & slotMask;
    }
    return nullptr;
}

[[nodiscard]] double evaluateJaggedFractureCenterlineOffsetMeters(std::uint64_t seed, double alongMeters,
                                                                  double segmentSpacingMeters,
                                                                  double amplitudeMeters) noexcept {
    const double scaled = alongMeters / std::max(segmentSpacingMeters, 0.5);
    const auto integerSegment = static_cast<std::int64_t>(std::floor(scaled));
    const double fraction = scaled - static_cast<double>(integerSegment);
    const auto sampleNode = [&](std::int64_t nodeIndex) noexcept -> double {
        const std::uint64_t hash = simulation::crustalImpacts::advanceDeterministicImpactHash(
            seed ^ (static_cast<std::uint64_t>(nodeIndex) * 0x9E3779B97F4A7C15ULL));
        return simulation::crustalImpacts::hashToUnitOpenClosedDouble(hash) * 2.0 - 1.0;
    };
    const double primaryOffset =
        (sampleNode(integerSegment) * (1.0 - fraction) + sampleNode(integerSegment + 1) * fraction) * amplitudeMeters;
    const double fineScaled = alongMeters / std::max(0.35 * segmentSpacingMeters, 0.35);
    const auto fineSegment = static_cast<std::int64_t>(std::floor(fineScaled));
    const double fineFraction = fineScaled - static_cast<double>(fineSegment);
    const double fineOffset = (sampleNode(fineSegment * 13 + 7) * (1.0 - fineFraction) +
                               sampleNode((fineSegment + 1) * 13 + 7) * fineFraction) *
                              (0.35 * amplitudeMeters);
    return primaryOffset + fineOffset;
}

struct FissureSegmentEvaluation {
    double carveDepthMeters = 0.0;
    double normalizedCrossDistance = 2.0;
    bool insideCleft = false;
};

[[nodiscard]] FissureSegmentEvaluation evaluateSingleFissureSegment(double alongMeters, double crossMeters,
                                                                    double halfLengthMeters,
                                                                    double maximumHalfWidthMeters,
                                                                    double maximumDepthMeters,
                                                                    std::uint64_t seed) noexcept {
    FissureSegmentEvaluation result{};
    const double normalizedAlong = std::abs(alongMeters) / std::max(halfLengthMeters, 1.0);
    if (normalizedAlong >= 1.0) {
        return result;
    }
    const double tipTaper = std::sqrt(std::max(0.0, 1.0 - normalizedAlong * normalizedAlong));
    const double jaggedCenter =
        evaluateJaggedFractureCenterlineOffsetMeters(seed, alongMeters, 2.8, 0.85 * maximumHalfWidthMeters) * tipTaper;
    const double widthJitter =
        0.78 + 0.36 * std::abs(evaluateJaggedFractureCenterlineOffsetMeters(seed ^ 0x51A7ULL, alongMeters, 2.2, 1.0));
    const double localHalfWidth = std::max(0.26, maximumHalfWidthMeters * tipTaper * widthJitter);
    const double crossDistance = std::abs(crossMeters - jaggedCenter);
    if (crossDistance >= localHalfWidth) {
        return result;
    }
    const double normalizedCross = crossDistance / localHalfWidth;
    const double profileFactor = std::pow(std::max(0.0, 1.0 - normalizedCross * normalizedCross), 0.72);
    result.carveDepthMeters = maximumDepthMeters * tipTaper * profileFactor;
    result.normalizedCrossDistance = normalizedCross;
    result.insideCleft = result.carveDepthMeters > 0.12;
    return result;
}

} // namespace

bool applyLiveSeismicLedgerOverlay(const LiveSeismicLedger& ledger, glm::dvec3 surfaceDirection,
                                   double& elevationMetersInOut, float& surfaceTemperatureKelvinInOut,
                                   glm::vec3& matteAlbedoRgbInOut, bool /*includeDiscreteRockfallVoxels*/) noexcept {
    // Always include permanent fissures, rockfall carves, and deposited talus across both the 0.25 m voxel ring and
    // the continuous heightfield past 60 m so permanent coseismic terrain never drops abruptly across the 60 m seam.
    if (ledger.fissures.empty() && ledger.rockfallCarves.empty() && ledger.depositedTalusPatches.empty()) {
        return false;
    }
    const core::Vector3Double queryDirection{surfaceDirection.x, surfaceDirection.y, surfaceDirection.z};
    bool modified = false;

    for (const auto& fissure : ledger.fissures) {
        if (core::computeDotProduct(queryDirection, fissure.boundingCenterDirection) < fissure.minimumNormalDot) {
            continue;
        }
        glm::dvec2 localTangentMeters{0.0, 0.0};
        if (!surfaceBolides::projectDirectionToPatchChartMeters(fissure.strikeAxisUnit, fissure.centerDirectionUnit,
                                                                fissure.crossAxisUnit, surfaceDirection,
                                                                fissure.planetRadiusMeters, localTangentMeters)) {
            continue;
        }
        FissureSegmentEvaluation best = evaluateSingleFissureSegment(
            localTangentMeters.x, localTangentMeters.y, fissure.halfLengthMeters, fissure.maximumHalfWidthMeters,
            fissure.maximumDepthMeters, fissure.roughnessSeed);
        if (fissure.branchHalfLengthMeters > 1.0) {
            const double branchOriginAlong = fissure.branchStartNormalizedAlong * fissure.halfLengthMeters;
            const double relativeAlong = localTangentMeters.x - branchOriginAlong;
            const double cosineAngle = std::cos(fissure.branchAngleRadians);
            const double sineAngle = std::sin(fissure.branchAngleRadians);
            const double branchAlong = relativeAlong * cosineAngle + localTangentMeters.y * sineAngle;
            const double branchCross = -relativeAlong * sineAngle + localTangentMeters.y * cosineAngle;
            if (branchAlong >= 0.0 && branchAlong <= 2.0 * fissure.branchHalfLengthMeters) {
                const FissureSegmentEvaluation branchEvaluation = evaluateSingleFissureSegment(
                    branchAlong - fissure.branchHalfLengthMeters, branchCross, fissure.branchHalfLengthMeters,
                    0.72 * fissure.maximumHalfWidthMeters, 0.78 * fissure.maximumDepthMeters,
                    fissure.roughnessSeed ^ 0xB4A4C4ULL);
                if (branchEvaluation.carveDepthMeters > best.carveDepthMeters) {
                    best = branchEvaluation;
                }
            }
        }
        if (!best.insideCleft) {
            continue;
        }
        const bool holdsStaticCleftMelt = fissure.hasEmergentMelt && !fissure.meltTransferredToSurfaceFlow;
        const double netDepthMeters = holdsStaticCleftMelt
                                          ? std::max(0.25, best.carveDepthMeters - fissure.emergentMeltFillDepthMeters)
                                          : best.carveDepthMeters;
        elevationMetersInOut -= netDepthMeters;
        const bool onFloor = best.normalizedCrossDistance < 0.52;
        matteAlbedoRgbInOut = onFloor ? fissure.floorMatteAlbedoRgb : fissure.fracturedWallMatteAlbedoRgb;
        if (holdsStaticCleftMelt && best.normalizedCrossDistance < 0.62) {
            const double meltKelvin = evaluateFissureEmergentMeltTemperatureKelvin(fissure, ledger.currentTimestamp);
            if (meltKelvin > static_cast<double>(surfaceTemperatureKelvinInOut)) {
                const double floorGlowWeight = onFloor ? 1.0 : (1.0 - (best.normalizedCrossDistance - 0.52) / 0.10);
                const double blendedKelvin =
                    static_cast<double>(surfaceTemperatureKelvinInOut) +
                    floorGlowWeight * (meltKelvin - static_cast<double>(surfaceTemperatureKelvinInOut));
                surfaceTemperatureKelvinInOut =
                    std::max(surfaceTemperatureKelvinInOut, static_cast<float>(blendedKelvin));
            }
        }
        modified = true;
    }

    for (const auto& carve : ledger.rockfallCarves) {
        if (carve.columns.empty() ||
            core::computeDotProduct(queryDirection, carve.boundingCenterDirection) < carve.minimumNormalDot) {
            continue;
        }
        glm::dvec2 chartMeters{0.0, 0.0};
        if (!surfaceBolides::projectDirectionToPatchChartMeters(carve.chartEastUnit, carve.chartUpUnit,
                                                                carve.chartSouthUnit, surfaceDirection,
                                                                carve.planetRadiusMeters, chartMeters)) {
            continue;
        }
        const std::int32_t cellX =
            static_cast<std::int32_t>(std::floor(chartMeters.x * surfaceBolides::depositedVoxelCellsPerMeter));
        const std::int32_t cellY =
            static_cast<std::int32_t>(std::floor(chartMeters.y * surfaceBolides::depositedVoxelCellsPerMeter));
        if (cellX < carve.minimumCellX || cellX > carve.maximumCellX || cellY < carve.minimumCellY ||
            cellY > carve.maximumCellY) {
            continue;
        }
        if (const auto* carved = findRockfallCarvedColumn(carve, cellX, cellY); carved != nullptr) {
            elevationMetersInOut -= static_cast<double>(carved->removedHeightMeters);
            matteAlbedoRgbInOut = carved->exposedBedrockMatteAlbedoRgb;
            modified = true;
        }
    }

    for (const auto& talusPatch : ledger.depositedTalusPatches) {
        if (talusPatch.columns.empty() ||
            core::computeDotProduct(queryDirection, talusPatch.boundingCenterDirection) < talusPatch.minimumNormalDot) {
            continue;
        }
        glm::dvec2 chartMeters{0.0, 0.0};
        if (!surfaceBolides::projectDirectionToPatchChartMeters(talusPatch.chartEastUnit, talusPatch.chartUpUnit,
                                                                talusPatch.chartSouthUnit, surfaceDirection,
                                                                talusPatch.planetRadiusMeters, chartMeters)) {
            continue;
        }
        const std::int32_t cellX =
            static_cast<std::int32_t>(std::floor(chartMeters.x * surfaceBolides::depositedVoxelCellsPerMeter));
        const std::int32_t cellY =
            static_cast<std::int32_t>(std::floor(chartMeters.y * surfaceBolides::depositedVoxelCellsPerMeter));
        if (cellX < talusPatch.minimumCellX || cellX > talusPatch.maximumCellX || cellY < talusPatch.minimumCellY ||
            cellY > talusPatch.maximumCellY) {
            continue;
        }
        if (const auto* deposited = surfaceBolides::findDepositedVoxelColumn(talusPatch, cellX, cellY);
            deposited != nullptr) {
            elevationMetersInOut += static_cast<double>(deposited->addedHeightMeters);
            matteAlbedoRgbInOut = deposited->matteAlbedoRgb;
            modified = true;
        }
    }
    return modified;
}

} // namespace derivean::engine::seismicMechanics
