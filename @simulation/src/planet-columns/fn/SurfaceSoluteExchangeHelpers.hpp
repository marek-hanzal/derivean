#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-columns/schema/SurfaceFluidAndSoluteExchange.hpp"

#include <algorithm>
#include <cstddef>
#include <span>

namespace derivean::simulation::planetColumns {

// Ambient dissolved solute-to-unfrozen-surface-water mass ratios [kg solute / kg H2O] evaluated once before parallel
// subaqueous deposition passes so per-column withdrawals never exceed global conserved surface reservoirs (1T == NT).
struct AmbientSurfaceSoluteRatios {
    double carbonateSolutePerWaterMass = 0.0;
    double silicaSolutePerWaterMass = 0.0;
    double haliteSaltPerWaterMass = 0.0;
};

[[nodiscard]] inline AmbientSurfaceSoluteRatios computeAmbientSurfaceSoluteRatios(
    const PlanetColumns& columns, core::WorkQueue* workQueue = nullptr) {
    AmbientSurfaceSoluteRatios ratios{};
    const auto& atmosphere = columns.atmosphere;
    if (!(atmosphere.dissolvedSurfaceCarbonateMassKilograms > 0.0) &&
        !(atmosphere.dissolvedSurfaceSilicaMassKilograms > 0.0) &&
        !(atmosphere.dissolvedSurfaceSaltMassKilograms > 0.0)) {
        return ratios;
    }
    const std::size_t cellCount = columns.columnCount();
    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = computeDeterministicChunkCount(cellCount, chunkSize);
    DeterministicChunkBuffer<double> chunkUnfrozenWater(chunkCount, 0.0);
    double* chunkUnfrozenPointer = chunkUnfrozenWater.data();
    dispatchDeterministicChunks(cellCount, chunkSize, workQueue,
                                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                    world::CompensatedSum localWater{};
                                    for (std::size_t index = beginIndex; index < endIndex; ++index) {
                                        const double unfrozen =
                                            std::max(0.0, columns.waterMassKilograms[index] -
                                                              columns.surfaceIceMassKilograms[index]);
                                        if (unfrozen > 0.0) {
                                            world::accumulate(localWater, unfrozen);
                                        }
                                    }
                                    chunkUnfrozenPointer[chunkIndex] = world::combined(localWater);
                                });
    const double totalSurfaceWater = sumDeterministicChunkTotals(chunkUnfrozenWater.span()) +
                                     std::max(0.0, atmosphere.condensedSurfaceWaterMassKilograms);
    if (!(totalSurfaceWater > 0.0)) {
        return ratios;
    }
    const auto capRatio = [totalSurfaceWater](double reservoirMass, std::size_t soluteIndex) noexcept {
        if (!(reservoirMass > 0.0)) {
            return 0.0;
        }
        const double maximumFraction =
            columnStratigraphy::aqueousPoreSoluteTable[soluteIndex].maximumPhysicalSolutionMassFraction;
        const double maximumMassRatio = maximumFraction / std::max(1.0 - maximumFraction, 1.0e-6);
        return std::min(reservoirMass / totalSurfaceWater, maximumMassRatio);
    };
    ratios.carbonateSolutePerWaterMass =
        capRatio(atmosphere.dissolvedSurfaceCarbonateMassKilograms, columnStratigraphy::carbonateAqueousSoluteIndex);
    ratios.silicaSolutePerWaterMass =
        capRatio(atmosphere.dissolvedSurfaceSilicaMassKilograms, columnStratigraphy::silicaAndIronAqueousSoluteIndex);
    ratios.haliteSaltPerWaterMass =
        capRatio(atmosphere.dissolvedSurfaceSaltMassKilograms, columnStratigraphy::haliteSaltsAqueousSoluteIndex);
    return ratios;
}

// Compensated accumulator for deterministic per-chunk surface water runoff & dissolved solute exchange sums.
struct CompensatedSurfaceFluidAndSoluteExchange {
    world::CompensatedSum runoffWater{};
    world::CompensatedSum carbonateSolute{};
    world::CompensatedSum silicaSolute{};
    world::CompensatedSum haliteSalt{};

    void accumulate(const SurfaceFluidAndSoluteExchange& exchange) noexcept {
        if (exchange.surfaceRunoffWaterMassKilograms != 0.0) {
            world::accumulate(runoffWater, exchange.surfaceRunoffWaterMassKilograms);
        }
        if (exchange.dissolvedCarbonateSoluteMassKilograms != 0.0) {
            world::accumulate(carbonateSolute, exchange.dissolvedCarbonateSoluteMassKilograms);
        }
        if (exchange.dissolvedSilicaSoluteMassKilograms != 0.0) {
            world::accumulate(silicaSolute, exchange.dissolvedSilicaSoluteMassKilograms);
        }
        if (exchange.dissolvedHaliteSaltMassKilograms != 0.0) {
            world::accumulate(haliteSalt, exchange.dissolvedHaliteSaltMassKilograms);
        }
    }

    [[nodiscard]] SurfaceFluidAndSoluteExchange combined() const noexcept {
        return SurfaceFluidAndSoluteExchange{
            .surfaceRunoffWaterMassKilograms = world::combined(runoffWater),
            .dissolvedCarbonateSoluteMassKilograms = world::combined(carbonateSolute),
            .dissolvedSilicaSoluteMassKilograms = world::combined(silicaSolute),
            .dissolvedHaliteSaltMassKilograms = world::combined(haliteSalt),
        };
    }
};

[[nodiscard]] inline SurfaceFluidAndSoluteExchange sumDeterministicSurfaceExchangeChunks(
    std::span<const SurfaceFluidAndSoluteExchange> chunks) noexcept {
    CompensatedSurfaceFluidAndSoluteExchange total{};
    for (const auto& chunk : chunks) {
        total.accumulate(chunk);
    }
    return total.combined();
}

inline void commitSurfaceFluidAndSoluteExchangeToAtmosphere(PlanetColumns& columns,
                                                            const SurfaceFluidAndSoluteExchange& exchange) noexcept {
    if (exchange.surfaceRunoffWaterMassKilograms != 0.0) {
        columns.atmosphere.condensedSurfaceWaterMassKilograms = std::max(
            0.0, columns.atmosphere.condensedSurfaceWaterMassKilograms + exchange.surfaceRunoffWaterMassKilograms);
    }
    if (exchange.dissolvedCarbonateSoluteMassKilograms != 0.0) {
        columns.atmosphere.dissolvedSurfaceCarbonateMassKilograms =
            std::max(0.0, columns.atmosphere.dissolvedSurfaceCarbonateMassKilograms +
                              exchange.dissolvedCarbonateSoluteMassKilograms);
    }
    if (exchange.dissolvedSilicaSoluteMassKilograms != 0.0) {
        columns.atmosphere.dissolvedSurfaceSilicaMassKilograms = std::max(
            0.0, columns.atmosphere.dissolvedSurfaceSilicaMassKilograms + exchange.dissolvedSilicaSoluteMassKilograms);
    }
    if (exchange.dissolvedHaliteSaltMassKilograms != 0.0) {
        columns.atmosphere.dissolvedSurfaceSaltMassKilograms = std::max(
            0.0, columns.atmosphere.dissolvedSurfaceSaltMassKilograms + exchange.dissolvedHaliteSaltMassKilograms);
    }
}

} // namespace derivean::simulation::planetColumns
