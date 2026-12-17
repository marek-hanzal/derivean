#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/SplatTileImpactCraters.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::regionalCrustCascade {

// Applies conservative two-layer crater excavation & rim/ejecta emplacement onto intactElevationMeters and
// granularThicknessMeters while keeping elevationMeters == intact + granular + mobileFluid exact.
// Excavated bowls strip granular cover first before exposing fresh subsurface intact bedrock; raised rims split into
// upturned bedrock collar plus loose breccia/ejecta regolith.
inline void applyTwoLayerCraterSplatToTile(const TileCraterSplatResult& craters, RegionalCrustTile& tileInOut,
                                           bool mergeWithExistingEjecta, core::WorkQueue* workQueue = nullptr) {
    if (craters.appliedCraterCount == 0U || tileInOut.elevationMeters.size() != regionalTileTotalCellCount ||
        tileInOut.intactElevationMeters.size() != regionalTileTotalCellCount ||
        tileInOut.granularThicknessMeters.size() != regionalTileTotalCellCount) {
        return;
    }
    tileInOut.hasAnyEjecta = tileInOut.hasAnyEjecta || craters.hasAnyEjecta;
    if (tileInOut.impactBrecciaDamage.size() != regionalTileTotalCellCount) {
        tileInOut.impactBrecciaDamage.assign(regionalTileTotalCellCount, 0.0f);
    }
    tileInOut.hasImpactBreccia = true;
    constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
    constexpr std::uint32_t rowsPerBatch = 16U;
    const std::size_t batchCount = (static_cast<std::size_t>(sideCells) + rowsPerBatch - 1U) / rowsPerBatch;

    const auto applyBatch = [&](std::size_t batchIndex) noexcept {
        const std::uint32_t beginRow = static_cast<std::uint32_t>(batchIndex * rowsPerBatch);
        const std::uint32_t endRow = std::min(beginRow + rowsPerBatch, sideCells);
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t cellIndex = rowOffset + column;
                const float deltaMeters = craters.elevationDeltaMeters[cellIndex];
                if (deltaMeters < 0.0f) {
                    const float erodedMeters = -deltaMeters;
                    const float strippedGranular = std::min(tileInOut.granularThicknessMeters[cellIndex], erodedMeters);
                    tileInOut.granularThicknessMeters[cellIndex] -= strippedGranular;
                    tileInOut.intactElevationMeters[cellIndex] -= (erodedMeters - strippedGranular);
                } else if (deltaMeters > 0.0f) {
                    const float ejectaFactor = craters.ejectaOpacity[cellIndex];
                    const float wallTalus = craters.wallTalusFraction[cellIndex];
                    const float granularShare = std::clamp(std::max(ejectaFactor, wallTalus), 0.25f, 1.0f);
                    const float addedGranular = granularShare * deltaMeters;
                    tileInOut.granularThicknessMeters[cellIndex] += addedGranular;
                    tileInOut.intactElevationMeters[cellIndex] += (deltaMeters - addedGranular);
                }
                tileInOut.elevationMeters[cellIndex] += deltaMeters;
                tileInOut.exhumationDepthMeters[cellIndex] += craters.excavationDepthMeters[cellIndex];
                // Keep impact breccia strictly separate from tectonic rockDamage so craters weaken for dry talus
                // collapse without driving tectonic Stage B scarp cones or Stage C thrust overhangs.
                const float baseBreccia = tileInOut.impactBrecciaDamage[cellIndex];
                tileInOut.impactBrecciaDamage[cellIndex] =
                    std::clamp(baseBreccia + (1.0f - baseBreccia) * craters.brecciaDamageBoost[cellIndex], 0.0f, 1.0f);

                const float newEjecta = craters.ejectaOpacity[cellIndex];
                if (!mergeWithExistingEjecta) {
                    tileInOut.ejectaOpacity[cellIndex] = newEjecta;
                    tileInOut.ejectaExhumationDepthMeters[cellIndex] =
                        tileInOut.exhumationDepthMeters[cellIndex] +
                        craters.excavatedEjectaStrataDepthMeters[cellIndex];
                } else if (newEjecta > 0.0f) {
                    const float oldEjecta = tileInOut.ejectaOpacity[cellIndex];
                    const float combinedOpacity = std::clamp(oldEjecta + (1.0f - oldEjecta) * newEjecta, 0.0f, 1.0f);
                    const float newDepth = tileInOut.exhumationDepthMeters[cellIndex] +
                                           craters.excavatedEjectaStrataDepthMeters[cellIndex];
                    const float blendWeight = newEjecta / std::max(oldEjecta + newEjecta, 1.0e-5f);
                    tileInOut.ejectaExhumationDepthMeters[cellIndex] =
                        tileInOut.ejectaExhumationDepthMeters[cellIndex] * (1.0f - blendWeight) +
                        newDepth * blendWeight;
                    tileInOut.ejectaOpacity[cellIndex] = combinedOpacity;
                }
            }
        }
    };
    if (workQueue != nullptr && batchCount > 1U) {
        workQueue->runBatch(batchCount, applyBatch);
    } else {
        for (std::size_t batchIndex = 0U; batchIndex < batchCount; ++batchIndex) {
            applyBatch(batchIndex);
        }
    }
}

} // namespace derivean::engine::regionalCrustCascade
