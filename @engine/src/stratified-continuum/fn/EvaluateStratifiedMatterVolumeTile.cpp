#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluateMultiSpanAirClearance.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>

namespace derivean::engine::stratifiedContinuum {
namespace {

[[nodiscard]] double evaluateSingleColumnSignedDistance(const StratifiedMatterVolume& volume, std::uint32_t eastIndex,
                                                        std::uint32_t northIndex, double elevationMeters) noexcept {
    const auto spans = getColumnSpans(volume, eastIndex, northIndex);
    double foundationTopMeters = volume.basalElevationMeters;
    std::array<std::pair<double, double>, 32U> detachedIntervals{};
    std::size_t detachedCount = 0U;

    for (const StratifiedColumnSpan& span : spans) {
        if (detachedCount == 0U && span.bottomElevationMeters <= foundationTopMeters + verticalContactToleranceMeters) {
            foundationTopMeters = std::max(foundationTopMeters, span.topElevationMeters);
            continue;
        }
        if (detachedCount > 0U && span.bottomElevationMeters <=
                                      detachedIntervals[detachedCount - 1U].second + verticalContactToleranceMeters) {
            detachedIntervals[detachedCount - 1U].second =
                std::max(detachedIntervals[detachedCount - 1U].second, span.topElevationMeters);
            continue;
        }
        if (detachedCount < detachedIntervals.size()) {
            detachedIntervals[detachedCount++] = {span.bottomElevationMeters, span.topElevationMeters};
        }
    }

    if (detachedCount == 0U) {
        return elevationMeters - foundationTopMeters;
    }

    const double highestTopMeters = detachedIntervals[detachedCount - 1U].second;
    if (elevationMeters <= foundationTopMeters) {
        return elevationMeters - foundationTopMeters;
    }
    double previousSolidTopMeters = foundationTopMeters;
    for (std::size_t intervalIndex = 0U; intervalIndex < detachedCount; ++intervalIndex) {
        const auto [intervalBottomMeters, intervalTopMeters] = detachedIntervals[intervalIndex];
        if (elevationMeters < intervalBottomMeters) {
            return std::min(elevationMeters - previousSolidTopMeters, intervalBottomMeters - elevationMeters);
        }
        if (elevationMeters <= intervalTopMeters) {
            return -std::min(elevationMeters - intervalBottomMeters, intervalTopMeters - elevationMeters);
        }
        previousSolidTopMeters = intervalTopMeters;
    }
    return elevationMeters - highestTopMeters;
}

[[nodiscard]] const StratifiedColumnSpan* findNearestVerticalSpan(std::span<const StratifiedColumnSpan> spans,
                                                                  double elevationMeters) noexcept {
    if (spans.empty()) {
        return nullptr;
    }
    const StratifiedColumnSpan* closestSpan = &spans.front();
    double minimumDistanceMeters = std::numeric_limits<double>::infinity();
    for (const StratifiedColumnSpan& span : spans) {
        const double verticalDistanceMeters =
            elevationMeters < span.bottomElevationMeters
                ? (span.bottomElevationMeters - elevationMeters)
                : (elevationMeters > span.topElevationMeters ? (elevationMeters - span.topElevationMeters) : 0.0);
        if (verticalDistanceMeters < minimumDistanceMeters) {
            minimumDistanceMeters = verticalDistanceMeters;
            closestSpan = &span;
        }
    }
    return closestSpan;
}

} // namespace

double evaluateStratifiedTileSignedDistanceMeters(const StratifiedMatterVolumeTile& tile,
                                                  const glm::dvec3& unitDirection, double elevationMeters,
                                                  double* perimeterBlendWeightOut) noexcept {
    glm::dvec2 localMeters{0.0, 0.0};
    double blendWeight = 0.0;
    if (!projectDirectionToStratifiedTileMeters(tile, unitDirection, localMeters, blendWeight)) {
        if (perimeterBlendWeightOut != nullptr) {
            *perimeterBlendWeightOut = 0.0;
        }
        return 1.0;
    }
    if (perimeterBlendWeightOut != nullptr) {
        *perimeterBlendWeightOut = blendWeight;
    }
    const StratifiedMatterVolume& volume = tile.volume;
    const double inverseSpacing = 1.0 / std::max(volume.columnSpacingMeters, 1.0e-3);
    const double continuousEast = std::clamp((localMeters.x - volume.originEastMeters) * inverseSpacing - 0.5, 0.0,
                                             static_cast<double>(volume.columnCountEast - 1U));
    const double continuousNorth = std::clamp((localMeters.y - volume.originNorthMeters) * inverseSpacing - 0.5, 0.0,
                                              static_cast<double>(volume.columnCountNorth - 1U));
    const auto eastZero = static_cast<std::uint32_t>(std::floor(continuousEast));
    const auto northZero = static_cast<std::uint32_t>(std::floor(continuousNorth));
    const std::uint32_t eastOne = std::min(eastZero + 1U, volume.columnCountEast - 1U);
    const std::uint32_t northOne = std::min(northZero + 1U, volume.columnCountNorth - 1U);
    const double fractionEast = continuousEast - static_cast<double>(eastZero);
    const double fractionNorth = continuousNorth - static_cast<double>(northZero);

    // Clamp each corner strictly as a function of its own column alone (independent of neighboring quad columns) so
    // the bilinear field is guaranteed C0 continuous across every shared cell edge while bounding tall abutment pillars
    // and staying identically linear (z - top_bilinear) on all slopes up to 3.0 m/cell (~71.5 deg).
    const double clampRadiusMeters = std::max(3.0 * volume.columnSpacingMeters, 3.0);
    const auto clampedCornerDistance = [&](std::uint32_t eastIndex, std::uint32_t northIndex) noexcept {
        return std::clamp(evaluateSingleColumnSignedDistance(volume, eastIndex, northIndex, elevationMeters),
                          -clampRadiusMeters, clampRadiusMeters);
    };
    const double weightZeroZero = (1.0 - fractionEast) * (1.0 - fractionNorth);
    const double weightOneZero = fractionEast * (1.0 - fractionNorth);
    const double weightZeroOne = (1.0 - fractionEast) * fractionNorth;
    const double weightOneOne = fractionEast * fractionNorth;
    return weightZeroZero * clampedCornerDistance(eastZero, northZero) +
           weightOneZero * clampedCornerDistance(eastOne, northZero) +
           weightZeroOne * clampedCornerDistance(eastZero, northOne) +
           weightOneOne * clampedCornerDistance(eastOne, northOne);
}

StratifiedContinuumVolumeSample sampleStratifiedTileMatterAtPoint(const StratifiedMatterVolumeTile& tile,
                                                                  const glm::dvec3& unitDirection,
                                                                  double elevationMeters) noexcept {
    StratifiedContinuumVolumeSample sample{};
    glm::dvec2 localMeters{0.0, 0.0};
    double blendWeight = 0.0;
    if (!projectDirectionToStratifiedTileMeters(tile, unitDirection, localMeters, blendWeight)) {
        return sample;
    }
    sample.blendWeight = blendWeight;
    sample.signedDistanceMeters = evaluateStratifiedTileSignedDistanceMeters(tile, unitDirection, elevationMeters);

    const StratifiedMatterVolume& volume = tile.volume;
    const double inverseSpacing = 1.0 / std::max(volume.columnSpacingMeters, 1.0e-3);
    const auto nearestEast =
        static_cast<std::uint32_t>(std::clamp(std::floor((localMeters.x - volume.originEastMeters) * inverseSpacing),
                                              0.0, static_cast<double>(volume.columnCountEast - 1U)));
    const auto nearestNorth =
        static_cast<std::uint32_t>(std::clamp(std::floor((localMeters.y - volume.originNorthMeters) * inverseSpacing),
                                              0.0, static_cast<double>(volume.columnCountNorth - 1U)));
    const StratifiedColumnSpan* span =
        findNearestVerticalSpan(getColumnSpans(volume, nearestEast, nearestNorth), elevationMeters);
    if (span == nullptr) {
        return sample;
    }
    const SolidMatrixPropertyRow& solidRow = resolveSolidMaterialRow(tile.catalog, span->materialPropertyRowIndex);
    const ReactiveSoluteSpeciesRow& speciesRow =
        resolveReactiveSoluteRow(tile.catalog, solidRow.primaryReactiveSpeciesRowIndex);
    sample.materialPropertyRowIndex = span->materialPropertyRowIndex;
    sample.carrierFluidPropertyRowIndex = span->poreFluid.carrierFluidPropertyRowIndex;
    sample.volumetricMatterClassTag = solidRow.volumetricMatterClassTag;
    sample.porosityFraction = span->porosityFraction;
    sample.cementationFraction = span->cementationFraction;
    sample.brittleDamageFraction = span->brittleDamageFraction;
    sample.temperatureKelvin = span->temperatureKelvin;
    sample.saturationFraction = span->poreFluid.saturationFraction;
    sample.wetDarkeningReflectanceFactor = span->poreFluid.wetDarkeningReflectanceFactor;
    sample.dryDiffuseAlbedoRgb = solidRow.dryDiffuseAlbedoRgb;
    sample.drySurfaceRoughness = solidRow.drySurfaceRoughness;
    sample.precipitateAlbedoRgb = speciesRow.precipitateAlbedoRgb;
    sample.precipitateAlbedoBlendScale = speciesRow.precipitateAlbedoBlendScale;
    sample.precipitateRoughnessDelta = speciesRow.precipitateRoughnessDelta;
    sample.hasCoveringSpan = true;
    return sample;
}

MultiSpanAirClearanceResult evaluateStratifiedTileAirClearance(const StratifiedMatterVolumeTile& tile,
                                                               const glm::dvec3& unitDirection,
                                                               double queryElevationMeters, double observerHeightMeters,
                                                               double observerClearanceRadiusMeters,
                                                               double& perimeterBlendWeightOut) noexcept {
    glm::dvec2 localMeters{0.0, 0.0};
    if (!projectDirectionToStratifiedTileMeters(tile, unitDirection, localMeters, perimeterBlendWeightOut)) {
        return MultiSpanAirClearanceResult{};
    }
    return evaluateMultiSpanVerticalSupportAndClearance(tile.volume, localMeters.x, localMeters.y, queryElevationMeters,
                                                        observerHeightMeters, observerClearanceRadiusMeters);
}

} // namespace derivean::engine::stratifiedContinuum
