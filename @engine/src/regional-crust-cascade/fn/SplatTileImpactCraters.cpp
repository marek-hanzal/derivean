#include "regional-crust-cascade/fn/SplatTileImpactCraters.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/CollectTileImpactCraters.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

TileCraterSplatResult splatTileImpactCraters(const RegionalCrustSourceView& sourceView, std::uint8_t tileFaceIndex,
                                             std::uint32_t tileX, std::uint32_t tileY, std::uint32_t faceGridResolution,
                                             std::span<const core::Vector3Double> cellUnitDirections,
                                             std::span<const std::uint32_t> touchedVoronoiCells,
                                             bool includeMacroCraters, std::uint32_t beginMesoscaleBand,
                                             std::uint32_t endMesoscaleBand, core::WorkQueue* workQueue,
                                             bool includeStageCMicroBands) {
    TileCraterSplatResult result{};
    if (sourceView.impactSpatialIndex == nullptr || cellUnitDirections.size() != regionalTileTotalCellCount) {
        return result;
    }

    const auto activeCraters = collectBoundedTileImpactCraters(
        sourceView, tileFaceIndex, tileX, tileY, faceGridResolution, touchedVoronoiCells, includeMacroCraters,
        beginMesoscaleBand, endMesoscaleBand, includeStageCMicroBands);
    result.appliedCraterCount = static_cast<std::uint32_t>(activeCraters.size());
    if (activeCraters.empty()) {
        return result;
    }

    result.elevationDeltaMeters.assign(regionalTileTotalCellCount, 0.0f);
    result.excavationDepthMeters.assign(regionalTileTotalCellCount, 0.0f);
    result.ejectaOpacity.assign(regionalTileTotalCellCount, 0.0f);
    result.excavatedEjectaStrataDepthMeters.assign(regionalTileTotalCellCount, 0.0f);
    result.brecciaDamageBoost.assign(regionalTileTotalCellCount, 0.0f);
    result.wallTalusFraction.assign(regionalTileTotalCellCount, 0.0f);

    std::vector<simulation::crustalImpacts::PreparedObliqueCraterGeometry> preparedGeometries;
    preparedGeometries.reserve(activeCraters.size());
    for (const auto& bounded : activeCraters) {
        preparedGeometries.push_back(simulation::crustalImpacts::prepareObliqueCraterGeometry(bounded.record));
    }

    const double planetRadiusMeters = sourceView.impactSpatialIndex->planetRadiusMeters;
    std::vector<std::uint8_t> rowHasEjecta(regionalTileTotalSideCells, 0U);
    const auto splatRowRange = [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        std::array<simulation::crustalImpacts::ImpactCraterSample, regionalTileTotalSideCells> rowSamples{};
        std::array<double, regionalTileTotalSideCells> rowWeightedEjectaDepth{};
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            rowSamples.fill(simulation::crustalImpacts::ImpactCraterSample{});
            rowWeightedEjectaDepth.fill(0.0);
            bool anyInRow = false;
            const std::size_t rowOffset = static_cast<std::size_t>(row) * regionalTileTotalSideCells;
            for (std::size_t craterSlot = 0U; craterSlot < activeCraters.size(); ++craterSlot) {
                const auto& bounded = activeCraters[craterSlot];
                if (row < bounded.minimumRow || row > bounded.maximumRow) {
                    continue;
                }
                anyInRow = true;
                const auto& geometry = preparedGeometries[craterSlot];
                for (std::uint32_t column = bounded.minimumColumn; column <= bounded.maximumColumn; ++column) {
                    simulation::crustalImpacts::accumulatePreparedCraterContribution(
                        bounded.record, geometry, cellUnitDirections[rowOffset + column], planetRadiusMeters,
                        rowSamples[column], rowWeightedEjectaDepth[column]);
                }
            }
            if (!anyInRow) {
                continue;
            }
            for (std::uint32_t column = 0U; column < regionalTileTotalSideCells; ++column) {
                const auto& sample = rowSamples[column];
                const std::size_t cellIndex = rowOffset + column;
                result.elevationDeltaMeters[cellIndex] = static_cast<float>(sample.elevationDeltaMeters);
                result.excavationDepthMeters[cellIndex] = static_cast<float>(sample.excavationDepthMeters);
                result.brecciaDamageBoost[cellIndex] = static_cast<float>(sample.brecciaDamageBoost);
                result.wallTalusFraction[cellIndex] = static_cast<float>(sample.wallTalusFraction);
                if (sample.ejectaThicknessMeters > 0.0) {
                    rowHasEjecta[row] = 1U;
                    result.ejectaOpacity[cellIndex] = static_cast<float>(-std::expm1(-std::min(
                        sample.ejectaThicknessMeters / simulation::crustalImpacts::ejectaOpticalBlanketingScaleMeters,
                        24.0)));
                    result.excavatedEjectaStrataDepthMeters[cellIndex] =
                        static_cast<float>(rowWeightedEjectaDepth[column] / sample.ejectaThicknessMeters);
                }
            }
        }
    };

    constexpr std::uint32_t rowsPerBatch = 16U;
    const std::size_t batchCount = (regionalTileTotalSideCells + rowsPerBatch - 1U) / rowsPerBatch;
    if (workQueue != nullptr && batchCount > 1U) {
        workQueue->runBatch(batchCount, [&](std::size_t batchIndex) noexcept {
            const std::uint32_t beginRow = static_cast<std::uint32_t>(batchIndex * rowsPerBatch);
            const std::uint32_t endRow = std::min(beginRow + rowsPerBatch, regionalTileTotalSideCells);
            splatRowRange(beginRow, endRow);
        });
    } else {
        splatRowRange(0U, regionalTileTotalSideCells);
    }

    for (const std::uint8_t flag : rowHasEjecta) {
        if (flag != 0U) {
            result.hasAnyEjecta = true;
            break;
        }
    }
    return result;
}

} // namespace derivean::engine::regionalCrustCascade
