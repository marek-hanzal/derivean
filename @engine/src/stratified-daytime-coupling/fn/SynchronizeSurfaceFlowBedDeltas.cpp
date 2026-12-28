#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

void synchronizeSurfaceFlowBedElevationDeltas(const stratifiedContinuum::StratifiedMatterVolume& volumeBefore,
                                              const stratifiedContinuum::StratifiedMatterVolume& volumeAfter,
                                              CoupledSurfaceFlowTarget* surfaceFlowTarget) {
    if (surfaceFlowTarget == nullptr || !surfaceFlowTarget->isValid() ||
        volumeBefore.columnCountEast != volumeAfter.columnCountEast ||
        volumeBefore.columnCountNorth != volumeAfter.columnCountNorth ||
        volumeBefore.columnSpanOffsets.size() != volumeAfter.columnSpanOffsets.size()) {
        return;
    }
    constexpr double minimumGeometricColumnDeltaMeters = 1.0e-6;
    const std::size_t flowCellCount = surfaceFlowTarget->state->cells.size();
    const double columnAreaSquareMeters = volumeAfter.columnSpacingMeters * volumeAfter.columnSpacingMeters;
    if (!(columnAreaSquareMeters > 0.0) || flowCellCount == 0U) {
        return;
    }

    std::vector<world::CompensatedSum> areaWeightedDeltaSums(flowCellCount);
    std::vector<double> coveredAreaSquareMeters(flowCellCount, 0.0);
    std::vector<std::uint8_t> cellHasGeometricDelta(flowCellCount, 0U);

    for (std::uint32_t northIndex = 0U; northIndex < volumeAfter.columnCountNorth; ++northIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < volumeAfter.columnCountEast; ++eastIndex) {
            const auto mappedCellIndex =
                mapStratifiedColumnToSurfaceFlowCellIndex(volumeAfter, eastIndex, northIndex, *surfaceFlowTarget);
            if (!mappedCellIndex) {
                continue;
            }
            const std::size_t flowCellIndex = *mappedCellIndex;
            coveredAreaSquareMeters[flowCellIndex] += columnAreaSquareMeters;

            const std::size_t columnIndex =
                static_cast<std::size_t>(northIndex) * static_cast<std::size_t>(volumeAfter.columnCountEast) +
                static_cast<std::size_t>(eastIndex);
            const std::size_t beforeBegin = volumeBefore.columnSpanOffsets[columnIndex];
            const std::size_t beforeEnd = volumeBefore.columnSpanOffsets[columnIndex + 1U];
            const std::size_t afterBegin = volumeAfter.columnSpanOffsets[columnIndex];
            const std::size_t afterEnd = volumeAfter.columnSpanOffsets[columnIndex + 1U];
            bool geometryChanged = (beforeEnd - beforeBegin) != (afterEnd - afterBegin);
            if (!geometryChanged) {
                for (std::size_t offset = 0U; offset < (afterEnd - afterBegin); ++offset) {
                    const auto& beforeSpan = volumeBefore.spans[beforeBegin + offset];
                    const auto& afterSpan = volumeAfter.spans[afterBegin + offset];
                    if (std::abs(afterSpan.bottomElevationMeters - beforeSpan.bottomElevationMeters) >
                            minimumGeometricColumnDeltaMeters ||
                        std::abs(afterSpan.topElevationMeters - beforeSpan.topElevationMeters) >
                            minimumGeometricColumnDeltaMeters) {
                        geometryChanged = true;
                        break;
                    }
                }
            }
            if (!geometryChanged) {
                continue;
            }
            const double referenceBedMeters = surfaceFlowTarget->state->cells[flowCellIndex].bedElevationMeters;
            const double beforeBedMeters =
                resolveColumnActiveSurfaceFlowBedElevationMeters(volumeBefore, columnIndex, referenceBedMeters);
            const double afterBedMeters =
                resolveColumnActiveSurfaceFlowBedElevationMeters(volumeAfter, columnIndex, referenceBedMeters);
            const double deltaMeters = afterBedMeters - beforeBedMeters;
            if (std::isfinite(deltaMeters) && std::abs(deltaMeters) > minimumGeometricColumnDeltaMeters) {
                world::accumulate(areaWeightedDeltaSums[flowCellIndex], deltaMeters * columnAreaSquareMeters);
                cellHasGeometricDelta[flowCellIndex] = 1U;
            }
        }
    }

    std::uint32_t wetCellCount = 0U;
    for (std::size_t flowCellIndex = 0U; flowCellIndex < flowCellCount; ++flowCellIndex) {
        if (cellHasGeometricDelta[flowCellIndex] != 0U) {
            const double flowCellAreaSquareMeters =
                std::max(surfaceFlowTarget->graph->cellAreasSquareMeters[flowCellIndex], 1.0e-12);
            const double effectiveAreaSquareMeters =
                std::max(flowCellAreaSquareMeters, coveredAreaSquareMeters[flowCellIndex]);
            const double appliedDeltaMeters =
                world::combined(areaWeightedDeltaSums[flowCellIndex]) / effectiveAreaSquareMeters;
            if (std::isfinite(appliedDeltaMeters) &&
                std::abs(appliedDeltaMeters) > minimumCoupledBedElevationChangeMeters) {
                surfaceFlowTarget->state->cells[flowCellIndex].bedElevationMeters += appliedDeltaMeters;
            }
        }
        if (surfaceFlowTarget->state->cells[flowCellIndex].mobileDepthMeters >
            simulation::surfaceFlow::defaultWettingThresholdMeters) {
            ++wetCellCount;
        }
    }
    if (surfaceFlowTarget->localPatch != nullptr) {
        surfaceFlowTarget->localPatch->wetCellCount = wetCellCount;
        surfaceFlowTarget->localPatch->hasActiveMobileFlow = (wetCellCount > 0U);
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
