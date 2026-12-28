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

struct ColumnSignedDistanceCorner {
    double foundationTopMeters = 0.0;
    double clampedMultiSpanDistanceMeters = 0.0;
    double detachedIndicator = 0.0;
};

[[nodiscard]] ColumnSignedDistanceCorner evaluateSingleColumnCorner(const StratifiedMatterVolume& volume,
                                                                    std::uint32_t eastIndex, std::uint32_t northIndex,
                                                                    double elevationMeters,
                                                                    double clampRadiusMeters) noexcept {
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
        return ColumnSignedDistanceCorner{
            .foundationTopMeters = foundationTopMeters,
            .clampedMultiSpanDistanceMeters =
                std::clamp(elevationMeters - foundationTopMeters, -clampRadiusMeters, clampRadiusMeters),
            .detachedIndicator = 0.0,
        };
    }

    const double highestTopMeters = detachedIntervals[detachedCount - 1U].second;
    double rawMultiSpanDistanceMeters = elevationMeters - highestTopMeters;
    if (elevationMeters <= foundationTopMeters) {
        rawMultiSpanDistanceMeters = elevationMeters - foundationTopMeters;
    } else {
        double previousSolidTopMeters = foundationTopMeters;
        for (std::size_t intervalIndex = 0U; intervalIndex < detachedCount; ++intervalIndex) {
            const auto [intervalBottomMeters, intervalTopMeters] = detachedIntervals[intervalIndex];
            if (elevationMeters < intervalBottomMeters) {
                rawMultiSpanDistanceMeters =
                    std::min(elevationMeters - previousSolidTopMeters, intervalBottomMeters - elevationMeters);
                break;
            }
            if (elevationMeters <= intervalTopMeters) {
                rawMultiSpanDistanceMeters =
                    -std::min(elevationMeters - intervalBottomMeters, intervalTopMeters - elevationMeters);
                break;
            }
            previousSolidTopMeters = intervalTopMeters;
        }
    }
    return ColumnSignedDistanceCorner{
        .foundationTopMeters = foundationTopMeters,
        .clampedMultiSpanDistanceMeters = std::clamp(rawMultiSpanDistanceMeters, -clampRadiusMeters, clampRadiusMeters),
        .detachedIndicator = 1.0,
    };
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

    // Every corner depends strictly on its own column (eastIndex, northIndex), guaranteeing exact C0 continuity across
    // all grid edges while keeping single-span slopes/cliffs identically linear (alpha == 0 -> z - top_bilinear, zero
    // stair-stepping at any cliff angle) and bounding tall abutment pillars cleanly next to multi-span air gaps.
    const double clampRadiusMeters = std::max(2.0 * volume.columnSpacingMeters, 2.0);
    const ColumnSignedDistanceCorner cornerZeroZero =
        evaluateSingleColumnCorner(volume, eastZero, northZero, elevationMeters, clampRadiusMeters);
    const ColumnSignedDistanceCorner cornerOneZero =
        evaluateSingleColumnCorner(volume, eastOne, northZero, elevationMeters, clampRadiusMeters);
    const ColumnSignedDistanceCorner cornerZeroOne =
        evaluateSingleColumnCorner(volume, eastZero, northOne, elevationMeters, clampRadiusMeters);
    const ColumnSignedDistanceCorner cornerOneOne =
        evaluateSingleColumnCorner(volume, eastOne, northOne, elevationMeters, clampRadiusMeters);

    const double weightZeroZero = (1.0 - fractionEast) * (1.0 - fractionNorth);
    const double weightOneZero = fractionEast * (1.0 - fractionNorth);
    const double weightZeroOne = (1.0 - fractionEast) * fractionNorth;
    const double weightOneOne = fractionEast * fractionNorth;
    const double blendedFoundationTopMeters =
        weightZeroZero * cornerZeroZero.foundationTopMeters + weightOneZero * cornerOneZero.foundationTopMeters +
        weightZeroOne * cornerZeroOne.foundationTopMeters + weightOneOne * cornerOneOne.foundationTopMeters;
    const double foundationSignedDistanceMeters = elevationMeters - blendedFoundationTopMeters;
    const double multiSpanSignedDistanceMeters = weightZeroZero * cornerZeroZero.clampedMultiSpanDistanceMeters +
                                                 weightOneZero * cornerOneZero.clampedMultiSpanDistanceMeters +
                                                 weightZeroOne * cornerZeroOne.clampedMultiSpanDistanceMeters +
                                                 weightOneOne * cornerOneOne.clampedMultiSpanDistanceMeters;
    const double detachedAlpha =
        weightZeroZero * cornerZeroZero.detachedIndicator + weightOneZero * cornerOneZero.detachedIndicator +
        weightZeroOne * cornerZeroOne.detachedIndicator + weightOneOne * cornerOneOne.detachedIndicator;
    const double oneMinusAlpha = 1.0 - detachedAlpha;
    const double oneMinusAlphaSquared = oneMinusAlpha * oneMinusAlpha;
    const double multiSpanBlendBeta = 1.0 - oneMinusAlphaSquared * oneMinusAlphaSquared;
    return (1.0 - multiSpanBlendBeta) * foundationSignedDistanceMeters +
           multiSpanBlendBeta * multiSpanSignedDistanceMeters;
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
