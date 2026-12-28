#include "horizon-envelope-pyramid/fn/BuildHorizonEnvelopePyramid.hpp"

#include "horizon-envelope-pyramid/constant/HorizonEnvelopeConstants.hpp"
#include "horizon-envelope-pyramid/fn/EvaluateSphericalCurvature.hpp"
#include "horizon-envelope-pyramid/fn/QueryHorizonEnvelopePyramid.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::engine::horizonEnvelopePyramid {
namespace {

[[nodiscard]] float evaluateSmoothRamp(double lowerBound, double upperBound, double value) noexcept {
    const double span = upperBound - lowerBound;
    if (!(span > 1.0e-9)) {
        return value >= upperBound ? 1.0f : 0.0f;
    }
    const double normalized = std::clamp((value - lowerBound) / span, 0.0, 1.0);
    return static_cast<float>(normalized * normalized * (3.0 - 2.0 * normalized));
}

[[nodiscard]] std::size_t cellLinearIndex(std::uint32_t eastIndex, std::uint32_t southIndex,
                                          std::uint32_t sideCells) noexcept {
    return static_cast<std::size_t>(southIndex) * static_cast<std::size_t>(sideCells) +
           static_cast<std::size_t>(eastIndex);
}

[[nodiscard]] HorizonEnvelopeCell reduceFourChildCells(const std::array<HorizonEnvelopeCell, 4>& children,
                                                       double childSpacingMeters) noexcept {
    const float quarterSpacing = static_cast<float>(0.25 * childSpacingMeters);
    const std::array<float, 4> childCenterEastOffsets{-quarterSpacing, quarterSpacing, -quarterSpacing, quarterSpacing};
    const std::array<float, 4> childCenterSouthOffsets{-quarterSpacing, -quarterSpacing, quarterSpacing,
                                                       quarterSpacing};

    float maximumElevation = children[0].maximumElevationMeters;
    float minimumElevation = children[0].minimumElevationMeters;
    float maximumBreaklineRelief = children[0].maximumBreaklineReliefMeters;
    float peakOffsetEast = children[0].peakOffsetEastMeters + childCenterEastOffsets[0];
    float peakOffsetSouth = children[0].peakOffsetSouthMeters + childCenterSouthOffsets[0];
    double meanAccumulator = static_cast<double>(children[0].meanElevationMeters);
    double peakConvexityMeters = std::max(0.0, static_cast<double>(children[0].signedFeatureCurvatureMeters));
    double troughConcavityMeters = std::max(0.0, -static_cast<double>(children[0].signedFeatureCurvatureMeters));

    for (std::size_t childIndex = 1U; childIndex < 4U; ++childIndex) {
        const HorizonEnvelopeCell& child = children[childIndex];
        if (child.maximumElevationMeters > maximumElevation) {
            maximumElevation = child.maximumElevationMeters;
            peakOffsetEast = child.peakOffsetEastMeters + childCenterEastOffsets[childIndex];
            peakOffsetSouth = child.peakOffsetSouthMeters + childCenterSouthOffsets[childIndex];
        }
        minimumElevation = std::min(minimumElevation, child.minimumElevationMeters);
        maximumBreaklineRelief = std::max(maximumBreaklineRelief, child.maximumBreaklineReliefMeters);
        meanAccumulator += static_cast<double>(child.meanElevationMeters);
        peakConvexityMeters = std::max(peakConvexityMeters, static_cast<double>(child.signedFeatureCurvatureMeters));
        troughConcavityMeters =
            std::max(troughConcavityMeters, -static_cast<double>(child.signedFeatureCurvatureMeters));
    }

    const double meanElevation = 0.25 * meanAccumulator;
    const double reliefSpan = static_cast<double>(maximumElevation) - static_cast<double>(minimumElevation);
    maximumBreaklineRelief = std::max(maximumBreaklineRelief, static_cast<float>(reliefSpan));

    // Lipschitz-continuous signed asymmetry + convexity blend: stays exact at meanElevation on smooth planar flanks
    // (zero 1-ULP binary flip) while retaining > 95% crest/trough height on sharp ridges and incised valleys.
    const double ridgeProminence = static_cast<double>(maximumElevation) - meanElevation;
    const double troughDepth = meanElevation - static_cast<double>(minimumElevation);
    const double halfReliefSpan = std::max(0.5 * reliefSpan, 1.0e-6);
    const double skewnessSignal = (ridgeProminence - troughDepth) / halfReliefSpan;
    const double netCurvatureMeters = peakConvexityMeters - troughConcavityMeters;
    const double curvatureScaleMeters = std::max(0.25 * reliefSpan, ridgeProminenceBlendStartMeters);
    const double signedFeatureBias = std::clamp(skewnessSignal + netCurvatureMeters / curvatureScaleMeters, -1.0, 1.0);

    const double prominenceWeight = static_cast<double>(
        evaluateSmoothRamp(ridgeProminenceBlendStartMeters, ridgeProminenceBlendEndMeters, reliefSpan));
    const double targetDeltaMeters =
        signedFeatureBias >= 0.0 ? (signedFeatureBias * ridgeProminence) : (signedFeatureBias * troughDepth);
    const float dominantElevation = static_cast<float>(meanElevation + prominenceWeight * targetDeltaMeters);

    return HorizonEnvelopeCell{
        .maximumElevationMeters = maximumElevation,
        .minimumElevationMeters = minimumElevation,
        .meanElevationMeters = static_cast<float>(meanElevation),
        .dominantElevationMeters = dominantElevation,
        .maximumBreaklineReliefMeters = maximumBreaklineRelief,
        .signedFeatureCurvatureMeters = static_cast<float>(netCurvatureMeters),
        .peakOffsetEastMeters = peakOffsetEast,
        .peakOffsetSouthMeters = peakOffsetSouth,
    };
}

template <typename IndexOperation>
void dispatchDeterministicRows(std::size_t itemCount, core::WorkQueue* workQueue, const IndexOperation& operation) {
    if (workQueue != nullptr && workQueue->threadCount() > 1U && itemCount > 1U) {
        workQueue->runBatch(itemCount, operation);
    } else {
        for (std::size_t itemIndex = 0U; itemIndex < itemCount; ++itemIndex) {
            operation(itemIndex);
        }
    }
}

} // namespace

HorizonEnvelopePyramid buildHorizonEnvelopePyramid(const HorizonEnvelopePyramidSpecification& specification,
                                                   std::span<const double> baseElevationsMeters,
                                                   core::WorkQueue* workQueue) {
    HorizonEnvelopePyramid pyramid{.specification = specification};
    const std::uint32_t sideCells = specification.baseGridSideCells;
    if (sideCells < 4U || !std::has_single_bit(sideCells) || !(specification.baseCellSpacingMeters > 0.0) ||
        !(specification.planetRadiusMeters > 0.0)) {
        return pyramid;
    }
    const std::size_t baseCellCount = static_cast<std::size_t>(sideCells) * static_cast<std::size_t>(sideCells);
    if (baseElevationsMeters.size() != baseCellCount) {
        return pyramid;
    }

    HorizonEnvelopeLevel baseLevel{
        .levelIndex = 0U,
        .gridSideCells = sideCells,
        .cellSpacingMeters = specification.baseCellSpacingMeters,
        .cells = std::vector<HorizonEnvelopeCell>(baseCellCount),
    };
    dispatchDeterministicRows(sideCells, workQueue, [&](std::size_t rowIndex) {
        const auto southIndex = static_cast<std::uint32_t>(rowIndex);
        const std::uint32_t northNeighbor = southIndex > 0U ? (southIndex - 1U) : 0U;
        const std::uint32_t southNeighbor = southIndex + 1U < sideCells ? (southIndex + 1U) : (sideCells - 1U);
        for (std::uint32_t eastIndex = 0U; eastIndex < sideCells; ++eastIndex) {
            const std::uint32_t westNeighbor = eastIndex > 0U ? (eastIndex - 1U) : 0U;
            const std::uint32_t eastNeighbor = eastIndex + 1U < sideCells ? (eastIndex + 1U) : (sideCells - 1U);
            const std::size_t index = cellLinearIndex(eastIndex, southIndex, sideCells);
            const double centerElevation = baseElevationsMeters[index];
            const double westElevation = baseElevationsMeters[cellLinearIndex(westNeighbor, southIndex, sideCells)];
            const double eastElevation = baseElevationsMeters[cellLinearIndex(eastNeighbor, southIndex, sideCells)];
            const double northElevation = baseElevationsMeters[cellLinearIndex(eastIndex, northNeighbor, sideCells)];
            const double southElevation = baseElevationsMeters[cellLinearIndex(eastIndex, southNeighbor, sideCells)];
            const double maximumJumpMeters =
                std::max({std::abs(centerElevation - westElevation), std::abs(centerElevation - eastElevation),
                          std::abs(centerElevation - northElevation), std::abs(centerElevation - southElevation)});
            const bool isInteriorCell =
                eastIndex > 0U && eastIndex + 1U < sideCells && southIndex > 0U && southIndex + 1U < sideCells;
            const double signedCurvatureMeters =
                isInteriorCell
                    ? (centerElevation - 0.25 * (westElevation + eastElevation + northElevation + southElevation))
                    : 0.0;
            const auto centerFloat = static_cast<float>(centerElevation);
            baseLevel.cells[index] = HorizonEnvelopeCell{
                .maximumElevationMeters = centerFloat,
                .minimumElevationMeters = centerFloat,
                .meanElevationMeters = centerFloat,
                .dominantElevationMeters = centerFloat,
                .maximumBreaklineReliefMeters = static_cast<float>(maximumJumpMeters),
                .signedFeatureCurvatureMeters = static_cast<float>(signedCurvatureMeters),
                .peakOffsetEastMeters = 0.0f,
                .peakOffsetSouthMeters = 0.0f,
            };
        }
    });
    pyramid.levels.push_back(std::move(baseLevel));

    while (pyramid.levels.back().gridSideCells > 1U) {
        const HorizonEnvelopeLevel& childLevel = pyramid.levels.back();
        const std::uint32_t parentSide = childLevel.gridSideCells / 2U;
        HorizonEnvelopeLevel parentLevel{
            .levelIndex = childLevel.levelIndex + 1U,
            .gridSideCells = parentSide,
            .cellSpacingMeters = childLevel.cellSpacingMeters * 2.0,
            .cells = std::vector<HorizonEnvelopeCell>(static_cast<std::size_t>(parentSide) *
                                                      static_cast<std::size_t>(parentSide)),
        };

        dispatchDeterministicRows(parentSide, workQueue, [&](std::size_t rowIndex) {
            const auto parentSouth = static_cast<std::uint32_t>(rowIndex);
            const std::uint32_t childSouth = parentSouth * 2U;
            for (std::uint32_t parentEast = 0U; parentEast < parentSide; ++parentEast) {
                const std::uint32_t childEast = parentEast * 2U;
                const std::array<HorizonEnvelopeCell, 4> children{
                    childLevel.cells[cellLinearIndex(childEast, childSouth, childLevel.gridSideCells)],
                    childLevel.cells[cellLinearIndex(childEast + 1U, childSouth, childLevel.gridSideCells)],
                    childLevel.cells[cellLinearIndex(childEast, childSouth + 1U, childLevel.gridSideCells)],
                    childLevel.cells[cellLinearIndex(childEast + 1U, childSouth + 1U, childLevel.gridSideCells)],
                };
                parentLevel.cells[cellLinearIndex(parentEast, parentSouth, parentSide)] =
                    reduceFourChildCells(children, childLevel.cellSpacingMeters);
            }
        });
        pyramid.levels.push_back(std::move(parentLevel));
    }

    std::uint32_t coneLevelIndex = 0U;
    for (std::uint32_t levelIndex = 0U; levelIndex < pyramid.levels.size(); ++levelIndex) {
        if (pyramid.levels[levelIndex].gridSideCells <= 16U) {
            coneLevelIndex = levelIndex;
            break;
        }
    }
    pyramid.shadowConeLevelIndex = coneLevelIndex;

    const std::uint32_t sectorCount = std::max(4U, specification.azimuthSectorCount);
    const HorizonEnvelopeLevel& coneLevel = pyramid.levels[coneLevelIndex];
    const std::uint32_t coneSide = coneLevel.gridSideCells;
    const double halfDomainExtentMeters = 0.5 * static_cast<double>(sideCells) * specification.baseCellSpacingMeters;
    const double domainOriginEastMeters = specification.centerOriginEastMeters - halfDomainExtentMeters;
    const double domainOriginSouthMeters = specification.centerOriginSouthMeters - halfDomainExtentMeters;

    pyramid.directionalShadowCones.resize(static_cast<std::size_t>(coneSide) * static_cast<std::size_t>(coneSide) *
                                          static_cast<std::size_t>(sectorCount));

    const auto computeShadowConesForCell = [&](std::size_t coneCellIndex) {
        const auto cellEast = static_cast<std::uint32_t>(coneCellIndex % coneSide);
        const auto cellSouth = static_cast<std::uint32_t>(coneCellIndex / coneSide);
        const double originEastMeters =
            domainOriginEastMeters + (static_cast<double>(cellEast) + 0.5) * coneLevel.cellSpacingMeters;
        const double originSouthMeters =
            domainOriginSouthMeters + (static_cast<double>(cellSouth) + 0.5) * coneLevel.cellSpacingMeters;
        const double originElevationMeters = static_cast<double>(coneLevel.cells[coneCellIndex].meanElevationMeters);
        const std::size_t coneBaseOffset = coneCellIndex * static_cast<std::size_t>(sectorCount);
        for (std::uint32_t sectorIndex = 0U; sectorIndex < sectorCount; ++sectorIndex) {
            const double azimuthRadians =
                (2.0 * std::numbers::pi * static_cast<double>(sectorIndex)) / static_cast<double>(sectorCount);
            pyramid.directionalShadowCones[coneBaseOffset + sectorIndex] =
                evaluateDirectionalHorizonCone(pyramid, originEastMeters, originSouthMeters, originElevationMeters,
                                               azimuthRadians, specification.maximumShadowConeRangeMeters);
        }
    };
    dispatchDeterministicRows(static_cast<std::size_t>(coneSide) * static_cast<std::size_t>(coneSide), workQueue,
                              computeShadowConesForCell);

    return pyramid;
}

} // namespace derivean::engine::horizonEnvelopePyramid
