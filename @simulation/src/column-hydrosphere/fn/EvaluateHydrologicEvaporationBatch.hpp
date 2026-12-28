#pragma once

#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicPrecipitationWeights.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "thermodynamics/fn/HighwayMathBatch.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {

struct EvaporationChunkTotals {
    double evaporatedMassKilograms = 0.0;
    double steadyWetEvaporationVolumeRate = 0.0;
    double weightedPotentialEvaporation = 0.0;
    double potentialEvaporationArea = 0.0;
};

// Evaluates Clausius-Clapeyron evaporation in 64-column stack tiles with Highway SIMD batched exp / -expm1(-x),
// preserving exact ascending column reduction order and 1T == NT bitwise parity.
inline void evaluateHydrologicEvaporationRangeTiled(
    const planetColumns::PlanetColumns& columns, const columnClimate::TwoDimensionalSurfaceWindField& surfaceWindField,
    std::span<const std::uint8_t> subBoilingMask, double baseAerodynamicWindFactor, double referenceSaturationPressure,
    double durationSeconds, bool extractEvaporation, bool uniformInsolation, std::size_t beginIndex,
    std::size_t endIndex, std::vector<double>& routedColumnWaterMassInOut, double* potentialEvaporationData,
    double* evaporativeFluxData, EvaporationChunkTotals& totalsOut) noexcept {
    constexpr std::size_t tileColumnCount = 64U;
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    const auto& grid = *columns.grid;

    world::CompensatedSum localEvaporatedMass{};
    world::CompensatedSum localSteadyWetVolumeRate{};
    world::CompensatedSum localWeightedPotential{};
    world::CompensatedSum localPotentialArea{};

    std::array<std::size_t, tileColumnCount> wetIndices{};
    std::array<double, tileColumnCount> wetMasses{};
    std::array<double, tileColumnCount> wetEvaporativeFluxes{};
    alignas(64) std::array<double, tileColumnCount> rawFractionArguments{};
    alignas(64) std::array<double, tileColumnCount> deepCapArguments{};
    alignas(64) std::array<double, tileColumnCount> rawFractions{};
    alignas(64) std::array<double, tileColumnCount> deepCapExponentials{};

    for (std::size_t blockBegin = beginIndex; blockBegin < endIndex; blockBegin += tileColumnCount) {
        const std::size_t blockEnd = std::min(blockBegin + tileColumnCount, endIndex);
        std::size_t wetCount = 0U;

        for (std::size_t cellIndex = blockBegin; cellIndex < blockEnd; ++cellIndex) {
            if (subBoilingMask[cellIndex] == 0U) {
                continue;
            }
            const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
            const double localAerodynamicWindFactor = resolveColumnEvaporationAerodynamicFactor(
                baseAerodynamicWindFactor, surfaceWindField, cellIndex, columns.waterMassKilograms[cellIndex] > 0.0,
                uniformInsolation);
            const double potentialRate = evaluatePotentialEvaporationMetersPerSecond(
                columns.surfaceTemperatureKelvin[cellIndex], columns.surfaceIceFraction[cellIndex],
                localAerodynamicWindFactor, referenceSaturationPressure);
            potentialEvaporationData[cellIndex] = potentialRate;
            world::accumulate(localWeightedPotential, area * potentialRate);
            world::accumulate(localPotentialArea, area);
            if (!extractEvaporation) {
                continue;
            }
            const double columnWaterMass = routedColumnWaterMassInOut[cellIndex];
            if (!(columnWaterMass > 0.0)) {
                continue;
            }
            const double workingDepthMeters = columnWaterMass / (area * waterDensity);
            const double availableMoistureSupplyFlux =
                columnWaterMass / (area * atmosphericMoistureResidenceTimeSeconds);
            const double evaporativeFlux = std::min(waterDensity * potentialRate, availableMoistureSupplyFlux);
            world::accumulate(localSteadyWetVolumeRate, area * (evaporativeFlux / waterDensity));

            wetIndices[wetCount] = cellIndex;
            wetMasses[wetCount] = columnWaterMass;
            wetEvaporativeFluxes[wetCount] = evaporativeFlux;
            rawFractionArguments[wetCount] = (potentialRate * durationSeconds) / workingDepthMeters;
            deepCapArguments[wetCount] = -workingDepthMeters / deepOceanTurnoverScaleDepthMeters;
            ++wetCount;
        }

        if (wetCount == 0U) {
            continue;
        }
        thermodynamics::evaluateOneMinusNegativeExpBatchHighway(rawFractionArguments.data(), rawFractions.data(),
                                                                wetCount);
        thermodynamics::evaluateExponentialBatchHighway(deepCapArguments.data(), deepCapExponentials.data(), wetCount);
        for (std::size_t wetOffset = 0U; wetOffset < wetCount; ++wetOffset) {
            const double deepOceanCap = minimumDeepOceanTurnoverCapFraction +
                                        (1.0 - minimumDeepOceanTurnoverCapFraction) * deepCapExponentials[wetOffset];
            const double columnWaterMass = wetMasses[wetOffset];
            const double evaporatedMass = columnWaterMass * std::min(rawFractions[wetOffset], deepOceanCap);
            if (evaporatedMass > 0.0) {
                const std::size_t cellIndex = wetIndices[wetOffset];
                routedColumnWaterMassInOut[cellIndex] = std::max(0.0, columnWaterMass - evaporatedMass);
                // Regularize steady-state PDE evaporative source [kg/(m^2*s)] by 9-day atmospheric moisture residence
                // time (Trenberth 1998) so flux vanishes continuously as water mass -> 0+ while remaining dt-invariant.
                evaporativeFluxData[cellIndex] = wetEvaporativeFluxes[wetOffset];
                world::accumulate(localEvaporatedMass, evaporatedMass);
            }
        }
    }

    totalsOut = EvaporationChunkTotals{
        .evaporatedMassKilograms = world::combined(localEvaporatedMass),
        .steadyWetEvaporationVolumeRate = world::combined(localSteadyWetVolumeRate),
        .weightedPotentialEvaporation = world::combined(localWeightedPotential),
        .potentialEvaporationArea = world::combined(localPotentialArea),
    };
}

} // namespace derivean::simulation::columnHydrosphere::detail
