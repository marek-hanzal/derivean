#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"

#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "deposited-voxel-grid/fn/DepositedVoxelChartProjection.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>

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
    std::size_t slotIndex = static_cast<std::size_t>(depositedVoxelGrid::hashDepositedVoxelCoordinateKey(
                                depositedVoxelGrid::packDepositedVoxelCoordinateKey(cellX, cellY))) &
                            slotMask;
    for (std::size_t probe = 0U; probe < slotCount; ++probe) {
        const std::uint32_t columnIndex = carve.cellHashSlots[slotIndex];
        if (columnIndex == depositedVoxelGrid::invalidDepositedVoxelColumnIndex) {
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

[[nodiscard]] double smoothstepUnitInterval(double value, double edgeStart, double edgeEnd) noexcept {
    const double fraction = std::clamp((value - edgeStart) / (edgeEnd - edgeStart), 0.0, 1.0);
    return fraction * fraction * (3.0 - 2.0 * fraction);
}

[[nodiscard]] double sampleFractureLatticeOctave(std::uint64_t seed, double alongMeters, double segmentSpacingMeters,
                                                 std::int64_t strideMultiplier, std::int64_t nodeOffset,
                                                 bool smoothCubicInterpolation) noexcept {
    const double scaled = alongMeters / std::max(segmentSpacingMeters, 0.35);
    const auto integerSegment = static_cast<std::int64_t>(std::floor(scaled));
    const double rawFraction = scaled - static_cast<double>(integerSegment);
    const double blendFraction =
        smoothCubicInterpolation ? (rawFraction * rawFraction * (3.0 - 2.0 * rawFraction)) : rawFraction;
    const auto sampleNode = [&](std::int64_t nodeIndex) noexcept -> double {
        const std::uint64_t hash = simulation::crustalImpacts::advanceDeterministicImpactHash(
            seed ^ (static_cast<std::uint64_t>(nodeIndex) * 0x9E3779B97F4A7C15ULL));
        return simulation::crustalImpacts::hashToUnitOpenClosedDouble(hash) * 2.0 - 1.0;
    };
    const double startValue = sampleNode(integerSegment * strideMultiplier + nodeOffset);
    const double endValue = sampleNode((integerSegment + 1) * strideMultiplier + nodeOffset);
    return startValue * (1.0 - blendFraction) + endValue * blendFraction;
}

[[nodiscard]] double evaluateMultiOctaveFissureMeanderMeters(std::uint64_t seed, double alongMeters,
                                                             double halfLengthMeters, double amplitudeMeters) noexcept {
    const double coarseSpacingMeters = std::clamp(0.55 * halfLengthMeters, 7.0, 18.0);
    const double mediumSpacingMeters = std::clamp(0.22 * halfLengthMeters, 3.0, 6.5);
    const double coarseOffset = sampleFractureLatticeOctave(seed, alongMeters, coarseSpacingMeters, 1, 0, true);
    const double mediumOffset =
        sampleFractureLatticeOctave(seed ^ 0x3D6F91A5ULL, alongMeters, mediumSpacingMeters, 7, 3, false);
    const double fineOffset = sampleFractureLatticeOctave(seed ^ 0x9B4C27E3ULL, alongMeters, 1.6, 13, 7, false);
    return amplitudeMeters * (0.62 * coarseOffset + 0.26 * mediumOffset + 0.12 * fineOffset);
}

[[nodiscard]] double evaluateFissureCenterlineCrossMeters(std::uint64_t seed, double alongMeters,
                                                          double halfLengthMeters) noexcept {
    const double normalizedAlong = std::abs(alongMeters) / std::max(halfLengthMeters, 1.0);
    if (normalizedAlong >= 1.0) {
        return 0.0;
    }
    const double tipTaper = std::sqrt(std::max(0.0, 1.0 - normalizedAlong * normalizedAlong));
    const double meanderAmplitudeMeters = std::clamp(0.11 * halfLengthMeters, 1.2, 3.2);
    return evaluateMultiOctaveFissureMeanderMeters(seed, alongMeters, halfLengthMeters, meanderAmplitudeMeters) *
           tipTaper;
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
    const double jaggedCenter = evaluateFissureCenterlineCrossMeters(seed, alongMeters, halfLengthMeters);
    const double widthModulation = 0.74 * sampleFractureLatticeOctave(seed ^ 0x51A7ULL, alongMeters, 3.2, 1, 0, false) +
                                   0.26 * sampleFractureLatticeOctave(seed ^ 0x51A7ULL, alongMeters, 1.2, 13, 7, false);
    const double widthJitter = std::clamp(0.76 + 0.42 * std::abs(widthModulation), 0.55, 1.25);
    const double localHalfWidth = maximumHalfWidthMeters * tipTaper * widthJitter;
    if (!(localHalfWidth > 1.0e-4)) {
        return result;
    }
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
        if (!depositedVoxelGrid::projectDirectionToPatchChartMeters(fissure.strikeAxisUnit, fissure.centerDirectionUnit,
                                                                    fissure.crossAxisUnit, surfaceDirection,
                                                                    fissure.planetRadiusMeters, localTangentMeters)) {
            continue;
        }
        FissureSegmentEvaluation best = evaluateSingleFissureSegment(
            localTangentMeters.x, localTangentMeters.y, fissure.halfLengthMeters, fissure.maximumHalfWidthMeters,
            fissure.maximumDepthMeters, fissure.roughnessSeed);
        if (fissure.branchHalfLengthMeters > 1.0) {
            const double branchOriginAlong = fissure.branchStartNormalizedAlong * fissure.halfLengthMeters;
            const double branchOriginCross = evaluateFissureCenterlineCrossMeters(
                fissure.roughnessSeed, branchOriginAlong, fissure.halfLengthMeters);
            const double relativeAlong = localTangentMeters.x - branchOriginAlong;
            const double relativeCross = localTangentMeters.y - branchOriginCross;
            const double cosineAngle = std::cos(fissure.branchAngleRadians);
            const double sineAngle = std::sin(fissure.branchAngleRadians);
            const double branchAlong = relativeAlong * cosineAngle + relativeCross * sineAngle;
            const double branchCross = -relativeAlong * sineAngle + relativeCross * cosineAngle;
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
        const double lipDarkeningBlend = (1.0 - smoothstepUnitInterval(best.normalizedCrossDistance, 0.58, 1.0)) *
                                         smoothstepUnitInterval(best.carveDepthMeters, 0.12, 0.70);
        const double floorBlend = 1.0 - smoothstepUnitInterval(best.normalizedCrossDistance, 0.32, 0.62);
        const glm::vec3 targetCleftAlbedoRgb =
            glm::mix(fissure.fracturedWallMatteAlbedoRgb, fissure.floorMatteAlbedoRgb, static_cast<float>(floorBlend));
        matteAlbedoRgbInOut =
            glm::mix(matteAlbedoRgbInOut, targetCleftAlbedoRgb, static_cast<float>(lipDarkeningBlend));
        if (holdsStaticCleftMelt && best.normalizedCrossDistance < 0.62) {
            const double meltKelvin = evaluateFissureEmergentMeltTemperatureKelvin(fissure, ledger.currentTimestamp);
            if (meltKelvin > static_cast<double>(surfaceTemperatureKelvinInOut)) {
                const double floorGlowWeight = 1.0 - smoothstepUnitInterval(best.normalizedCrossDistance, 0.52, 0.62);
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
        if (!depositedVoxelGrid::projectDirectionToPatchChartMeters(carve.chartEastUnit, carve.chartUpUnit,
                                                                    carve.chartSouthUnit, surfaceDirection,
                                                                    carve.planetRadiusMeters, chartMeters)) {
            continue;
        }
        const std::int32_t cellX =
            static_cast<std::int32_t>(std::floor(chartMeters.x * depositedVoxelGrid::depositedVoxelCellsPerMeter));
        const std::int32_t cellY =
            static_cast<std::int32_t>(std::floor(chartMeters.y * depositedVoxelGrid::depositedVoxelCellsPerMeter));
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
        if (!depositedVoxelGrid::projectDirectionToPatchChartMeters(talusPatch.chartEastUnit, talusPatch.chartUpUnit,
                                                                    talusPatch.chartSouthUnit, surfaceDirection,
                                                                    talusPatch.planetRadiusMeters, chartMeters)) {
            continue;
        }
        const std::int32_t cellX =
            static_cast<std::int32_t>(std::floor(chartMeters.x * depositedVoxelGrid::depositedVoxelCellsPerMeter));
        const std::int32_t cellY =
            static_cast<std::int32_t>(std::floor(chartMeters.y * depositedVoxelGrid::depositedVoxelCellsPerMeter));
        if (cellX < talusPatch.minimumCellX || cellX > talusPatch.maximumCellX || cellY < talusPatch.minimumCellY ||
            cellY > talusPatch.maximumCellY) {
            continue;
        }
        if (const auto* deposited = depositedVoxelGrid::findDepositedVoxelColumn(talusPatch, cellX, cellY);
            deposited != nullptr) {
            elevationMetersInOut += static_cast<double>(deposited->addedHeightMeters);
            matteAlbedoRgbInOut = deposited->matteAlbedoRgb;
            modified = true;
        }
    }
    return modified;
}

} // namespace derivean::engine::seismicMechanics
