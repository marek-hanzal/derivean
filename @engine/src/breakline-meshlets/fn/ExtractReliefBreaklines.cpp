#include "breakline-meshlets/fn/ExtractReliefBreaklines.hpp"

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::engine::breaklineMeshlets {
namespace {

[[nodiscard]] std::size_t gridLinearIndex(std::uint32_t eastIndex, std::uint32_t southIndex,
                                          std::uint32_t gridPointCountEast) noexcept {
    return static_cast<std::size_t>(southIndex) * static_cast<std::size_t>(gridPointCountEast) +
           static_cast<std::size_t>(eastIndex);
}

[[nodiscard]] double sampleBilinearElevationMeters(const StratifiedReliefTileInput& tileInput, double eastMeters,
                                                   double southMeters) noexcept {
    const double gridEast = std::clamp((eastMeters - tileInput.originEastMeters) / tileInput.nodeSpacingMeters, 0.0,
                                       static_cast<double>(tileInput.gridPointCountEast - 1U));
    const double gridSouth = std::clamp((southMeters - tileInput.originSouthMeters) / tileInput.nodeSpacingMeters, 0.0,
                                        static_cast<double>(tileInput.gridPointCountSouth - 1U));
    const auto lowerEast = static_cast<std::uint32_t>(std::floor(gridEast));
    const auto lowerSouth = static_cast<std::uint32_t>(std::floor(gridSouth));
    const std::uint32_t upperEast = std::min(lowerEast + 1U, tileInput.gridPointCountEast - 1U);
    const std::uint32_t upperSouth = std::min(lowerSouth + 1U, tileInput.gridPointCountSouth - 1U);
    const double fractionEast = gridEast - static_cast<double>(lowerEast);
    const double fractionSouth = gridSouth - static_cast<double>(lowerSouth);

    const double northWest =
        tileInput.surfaceElevationMeters[gridLinearIndex(lowerEast, lowerSouth, tileInput.gridPointCountEast)];
    const double northEast =
        tileInput.surfaceElevationMeters[gridLinearIndex(upperEast, lowerSouth, tileInput.gridPointCountEast)];
    const double southWest =
        tileInput.surfaceElevationMeters[gridLinearIndex(lowerEast, upperSouth, tileInput.gridPointCountEast)];
    const double southEast =
        tileInput.surfaceElevationMeters[gridLinearIndex(upperEast, upperSouth, tileInput.gridPointCountEast)];
    const double northValue = northWest + fractionEast * (northEast - northWest);
    const double southValue = southWest + fractionEast * (southEast - southWest);
    return northValue + fractionSouth * (southValue - northValue);
}

[[nodiscard]] bool preservesNeighborPlanformOrdering(const ExtractedTileBreaklines& extracted, std::uint32_t eastIndex,
                                                     std::uint32_t southIndex, std::uint32_t countEast,
                                                     glm::dvec3 candidateMeters, double spacingMeters) noexcept {
    const double marginMeters = 0.08 * spacingMeters;
    const glm::dvec3 westNeighbor =
        extracted.vertexPositionsMeters[gridLinearIndex(eastIndex - 1U, southIndex, countEast)];
    const glm::dvec3 eastNeighbor =
        extracted.vertexPositionsMeters[gridLinearIndex(eastIndex + 1U, southIndex, countEast)];
    const glm::dvec3 northNeighbor =
        extracted.vertexPositionsMeters[gridLinearIndex(eastIndex, southIndex - 1U, countEast)];
    const glm::dvec3 southNeighbor =
        extracted.vertexPositionsMeters[gridLinearIndex(eastIndex, southIndex + 1U, countEast)];
    return candidateMeters.x > westNeighbor.x + marginMeters && candidateMeters.x < eastNeighbor.x - marginMeters &&
           candidateMeters.z > northNeighbor.z + marginMeters && candidateMeters.z < southNeighbor.z - marginMeters;
}

void detectImplicitReliefBreaklines(const StratifiedReliefTileInput& tileInput,
                                    const BreaklineMeshletCompileOptions& compileOptions,
                                    ExtractedTileBreaklines& extracted) {
    const std::uint32_t countEast = tileInput.gridPointCountEast;
    const std::uint32_t countSouth = tileInput.gridPointCountSouth;
    const std::size_t nodeCount = static_cast<std::size_t>(countEast) * static_cast<std::size_t>(countSouth);
    const double inverseSpacing = 1.0 / tileInput.nodeSpacingMeters;
    const double inverseSpacingSquared = inverseSpacing * inverseSpacing;
    const bool hasShearField = tileInput.shearDiscontinuityDisplacementMeters.size() == nodeCount;
    const bool hasDrainageField = tileInput.drainageAccumulationSquareMeters.size() == nodeCount;

    for (std::uint32_t southIndex = 1U; southIndex + 1U < countSouth; ++southIndex) {
        for (std::uint32_t eastIndex = 1U; eastIndex + 1U < countEast; ++eastIndex) {
            const std::size_t centerIndex = gridLinearIndex(eastIndex, southIndex, countEast);
            const double centerElevation = tileInput.surfaceElevationMeters[centerIndex];
            const double westElevation = tileInput.surfaceElevationMeters[centerIndex - 1U];
            const double eastElevation = tileInput.surfaceElevationMeters[centerIndex + 1U];
            const double northElevation = tileInput.surfaceElevationMeters[centerIndex - countEast];
            const double southElevation = tileInput.surfaceElevationMeters[centerIndex + countEast];

            const double slopeWest = std::abs(centerElevation - westElevation) * inverseSpacing;
            const double slopeEast = std::abs(eastElevation - centerElevation) * inverseSpacing;
            const double slopeNorth = std::abs(centerElevation - northElevation) * inverseSpacing;
            const double slopeSouth = std::abs(southElevation - centerElevation) * inverseSpacing;
            const double maximumSlope = std::max({slopeWest, slopeEast, slopeNorth, slopeSouth});
            const double minimumSlope = std::min({slopeWest, slopeEast, slopeNorth, slopeSouth});

            const double curvatureEast =
                (westElevation - 2.0 * centerElevation + eastElevation) * inverseSpacingSquared;
            const double curvatureSouth =
                (northElevation - 2.0 * centerElevation + southElevation) * inverseSpacingSquared;

            std::uint8_t featureMask = 0U;
            if (maximumSlope >= compileOptions.steepWallSlopeGradientThreshold &&
                (maximumSlope - minimumSlope) >= compileOptions.breaklineSlopeBreakThreshold) {
                const double laplacian =
                    (westElevation + eastElevation + northElevation + southElevation) - 4.0 * centerElevation;
                featureMask |= static_cast<std::uint8_t>(laplacian < 0.0 ? BreaklineFeatureKind::SteepBenchCrown
                                                                         : BreaklineFeatureKind::SteepBenchToe);
            }
            if (std::min(curvatureEast, curvatureSouth) <= -compileOptions.ridgeProfileCurvatureThreshold &&
                ((centerElevation > westElevation && centerElevation > eastElevation) ||
                 (centerElevation > northElevation && centerElevation > southElevation))) {
                featureMask |= static_cast<std::uint8_t>(BreaklineFeatureKind::RidgeCrest);
            }
            const bool highDrainage = hasDrainageField && tileInput.drainageAccumulationSquareMeters[centerIndex] >=
                                                              compileOptions.drainageAccumulationThresholdSquareMeters;
            if (highDrainage ||
                (std::max(curvatureEast, curvatureSouth) >= compileOptions.talwegProfileCurvatureThreshold &&
                 ((centerElevation < westElevation && centerElevation < eastElevation) ||
                  (centerElevation < northElevation && centerElevation < southElevation)))) {
                featureMask |= static_cast<std::uint8_t>(BreaklineFeatureKind::DrainageTalweg);
            }
            if (hasShearField) {
                const double centerDisplacement = tileInput.shearDiscontinuityDisplacementMeters[centerIndex];
                const double displacementJump = std::max({
                    std::abs(centerDisplacement - tileInput.shearDiscontinuityDisplacementMeters[centerIndex - 1U]),
                    std::abs(centerDisplacement - tileInput.shearDiscontinuityDisplacementMeters[centerIndex + 1U]),
                    std::abs(centerDisplacement -
                             tileInput.shearDiscontinuityDisplacementMeters[centerIndex - countEast]),
                    std::abs(centerDisplacement -
                             tileInput.shearDiscontinuityDisplacementMeters[centerIndex + countEast]),
                });
                if (displacementJump >= compileOptions.shearDiscontinuityStepThresholdMeters) {
                    const double neighborMean =
                        0.25 * (westElevation + eastElevation + northElevation + southElevation);
                    featureMask |= static_cast<std::uint8_t>(centerElevation >= neighborMean
                                                                 ? BreaklineFeatureKind::DiscontinuityCrest
                                                                 : BreaklineFeatureKind::DiscontinuityToe);
                }
            }
            if (featureMask != 0U) {
                extracted.vertexFeatureMask[centerIndex] |= featureMask;
                extracted.vertexPenaltyWeight[centerIndex] =
                    std::max(extracted.vertexPenaltyWeight[centerIndex], compileOptions.breaklineQuadricPenaltyWeight);
            }
        }
    }
}

void alignExplicitBreaklineSegments(const StratifiedReliefTileInput& tileInput,
                                    const BreaklineMeshletCompileOptions& compileOptions,
                                    ExtractedTileBreaklines& extracted) {
    const std::uint32_t countEast = tileInput.gridPointCountEast;
    const std::uint32_t countSouth = tileInput.gridPointCountSouth;
    const double spacingMeters = tileInput.nodeSpacingMeters;
    const double maximumSnapMeters =
        std::clamp(compileOptions.maximumBreaklineSnapFraction, 0.0, 0.50) * spacingMeters + 1.0e-9;

    std::vector<double> bestSnapDistanceMeters(extracted.vertexPositionsMeters.size(),
                                               std::numeric_limits<double>::infinity());

    for (std::size_t segmentIndex = 0U; segmentIndex < tileInput.explicitBreaklines.size(); ++segmentIndex) {
        const BreaklineFeatureSegment& segment = tileInput.explicitBreaklines[segmentIndex];
        const double deltaEast = segment.endEastMeters - segment.startEastMeters;
        const double deltaSouth = segment.endSouthMeters - segment.startSouthMeters;
        if (deltaEast * deltaEast + deltaSouth * deltaSouth <= 1.0e-12) {
            continue;
        }
        const auto chainIdentifier = static_cast<std::uint32_t>(segmentIndex + 1U);
        const bool sweepAlongEast = std::abs(deltaEast) >= std::abs(deltaSouth);
        const std::uint32_t majorLimit = sweepAlongEast ? (countEast - 1U) : (countSouth - 1U);

        for (std::uint32_t majorIndex = 1U; majorIndex < majorLimit; ++majorIndex) {
            const double majorCoordinate = (sweepAlongEast ? tileInput.originEastMeters : tileInput.originSouthMeters) +
                                           static_cast<double>(majorIndex) * spacingMeters;
            const double rawFraction = sweepAlongEast ? ((majorCoordinate - segment.startEastMeters) / deltaEast)
                                                      : ((majorCoordinate - segment.startSouthMeters) / deltaSouth);
            if (rawFraction < -1.0e-6 || rawFraction > 1.0 + 1.0e-6) {
                continue;
            }
            const double clampedFraction = std::clamp(rawFraction, 0.0, 1.0);
            const double snappedEast =
                sweepAlongEast ? majorCoordinate : (segment.startEastMeters + clampedFraction * deltaEast);
            const double snappedSouth =
                sweepAlongEast ? (segment.startSouthMeters + clampedFraction * deltaSouth) : majorCoordinate;
            const double minorExact = sweepAlongEast ? ((snappedSouth - tileInput.originSouthMeters) / spacingMeters)
                                                     : ((snappedEast - tileInput.originEastMeters) / spacingMeters);
            const auto minorRounded = static_cast<std::int64_t>(std::llround(minorExact));
            const std::uint32_t minorLimit = sweepAlongEast ? (countSouth - 1U) : (countEast - 1U);
            if (minorRounded <= 0 || minorRounded >= static_cast<std::int64_t>(minorLimit)) {
                continue;
            }
            const std::uint32_t eastIndex = sweepAlongEast ? majorIndex : static_cast<std::uint32_t>(minorRounded);
            const std::uint32_t southIndex = sweepAlongEast ? static_cast<std::uint32_t>(minorRounded) : majorIndex;
            const double minorOriginal = (sweepAlongEast ? tileInput.originSouthMeters : tileInput.originEastMeters) +
                                         static_cast<double>(minorRounded) * spacingMeters;
            const double snapDistance = std::abs((sweepAlongEast ? snappedSouth : snappedEast) - minorOriginal);
            const std::size_t nodeIndex = gridLinearIndex(eastIndex, southIndex, countEast);
            if (snapDistance > maximumSnapMeters || snapDistance >= bestSnapDistanceMeters[nodeIndex]) {
                continue;
            }
            const double elevationMeters =
                segment.hasExplicitElevation
                    ? (segment.startElevationMeters +
                       clampedFraction * (segment.endElevationMeters - segment.startElevationMeters))
                    : sampleBilinearElevationMeters(tileInput, snappedEast, snappedSouth);
            const glm::dvec3 candidateMeters{snappedEast, elevationMeters, snappedSouth};
            if (!preservesNeighborPlanformOrdering(extracted, eastIndex, southIndex, countEast, candidateMeters,
                                                   spacingMeters)) {
                continue;
            }
            bestSnapDistanceMeters[nodeIndex] = snapDistance;
            extracted.vertexPositionsMeters[nodeIndex] = candidateMeters;
            extracted.vertexFeatureMask[nodeIndex] |= static_cast<std::uint8_t>(segment.featureKind);
            extracted.vertexBreaklineChainIdentifier[nodeIndex] = chainIdentifier;
            extracted.vertexPenaltyWeight[nodeIndex] =
                std::max(extracted.vertexPenaltyWeight[nodeIndex], segment.penaltyWeight);
        }
    }
}

} // namespace

ExtractedTileBreaklines extractReliefBreaklines(const StratifiedReliefTileInput& tileInput,
                                                const BreaklineMeshletCompileOptions& compileOptions) {
    ExtractedTileBreaklines extracted{};
    const std::size_t nodeCount = static_cast<std::size_t>(tileInput.gridPointCountEast) *
                                  static_cast<std::size_t>(tileInput.gridPointCountSouth);
    if (tileInput.gridPointCountEast < 3U || tileInput.gridPointCountSouth < 3U ||
        !(tileInput.nodeSpacingMeters > 0.0) || tileInput.surfaceElevationMeters.size() != nodeCount) {
        return extracted;
    }

    extracted.vertexPositionsMeters.resize(nodeCount);
    extracted.vertexFeatureMask.assign(nodeCount, 0U);
    extracted.vertexBreaklineChainIdentifier.assign(nodeCount, 0U);
    extracted.vertexPenaltyWeight.assign(nodeCount, 0.0);

    for (std::uint32_t southIndex = 0U; southIndex < tileInput.gridPointCountSouth; ++southIndex) {
        const double southMeters =
            tileInput.originSouthMeters + static_cast<double>(southIndex) * tileInput.nodeSpacingMeters;
        for (std::uint32_t eastIndex = 0U; eastIndex < tileInput.gridPointCountEast; ++eastIndex) {
            const std::size_t nodeIndex = gridLinearIndex(eastIndex, southIndex, tileInput.gridPointCountEast);
            const double eastMeters =
                tileInput.originEastMeters + static_cast<double>(eastIndex) * tileInput.nodeSpacingMeters;
            extracted.vertexPositionsMeters[nodeIndex] =
                glm::dvec3{eastMeters, tileInput.surfaceElevationMeters[nodeIndex], southMeters};
        }
    }

    detectImplicitReliefBreaklines(tileInput, compileOptions, extracted);
    alignExplicitBreaklineSegments(tileInput, compileOptions, extracted);
    return extracted;
}

} // namespace derivean::engine::breaklineMeshlets
