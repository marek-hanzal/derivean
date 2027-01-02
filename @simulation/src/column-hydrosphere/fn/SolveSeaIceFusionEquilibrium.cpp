#include "column-hydrosphere/fn/EvaluateColumnSeaIceInternal.hpp"

#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "thermodynamics/fn/BracketedIllinoisSolver.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {
namespace {

struct LocalColumnFusionOutcome {
    double energyIntoColumnJoules = 0.0;
    double postSurfaceTemperatureKelvin = 0.0;
};

struct LocalFusionChunkTotals {
    double solidAngle = 0.0;
    double weightedInitialTemperature = 0.0;
    double weightedPostTemperature = 0.0;
    double positiveEnergySum = 0.0;
    double netEnergySum = 0.0;
};

[[nodiscard]] LocalColumnFusionOutcome solveSingleColumnSeaIceFusion(const planetColumns::PlanetColumns& columns,
                                                                     std::size_t columnIndex,
                                                                     double cellAreaSquareMeters,
                                                                     double oceanCirculation, double localOceanHeatFlux,
                                                                     double durationSeconds) noexcept {
    const double initialTemperature = columns.surfaceTemperatureKelvin[columnIndex];
    const double waterMass = columns.waterMassKilograms[columnIndex];
    if (!(waterMass > 0.0) || !(cellAreaSquareMeters > 0.0)) {
        return {.energyIntoColumnJoules = 0.0, .postSurfaceTemperatureKelvin = initialTemperature};
    }

    const bool molten = planetColumns::hasSurfaceAccessiblePercolatingMelt(
        initialTemperature, columns.surfaceLiquidFraction[columnIndex],
        columns.lithosphereThicknessMeters[columnIndex]);
    const double priorIceMass = std::clamp(columns.surfaceIceMassKilograms[columnIndex], 0.0, waterMass);
    const double priorIceFraction = columns.surfaceIceFraction[columnIndex];
    const double basalHeatFlux = columns.basalHeatFluxWattsPerSquareMeter[columnIndex];

    const auto evaluateEnergyAtDelta = [&](double deltaTemperatureKelvin) noexcept -> double {
        const double shiftedTemperature =
            std::max(material::cosmicMicrowaveBackgroundTemperatureKelvin, initialTemperature + deltaTemperatureKelvin);
        const auto sample = evaluateColumnSeaIceOverDuration(
            waterMass, cellAreaSquareMeters, molten, shiftedTemperature, basalHeatFlux, oceanCirculation,
            localOceanHeatFlux, priorIceMass, priorIceFraction, durationSeconds);
        return (sample.iceMassKilograms - priorIceMass) * waterLatentHeatOfFusionJoulesPerKilogram;
    };

    const double rawInitialEnergy = evaluateEnergyAtDelta(0.0);
    if (std::abs(rawInitialEnergy) <= 1.0) {
        return {.energyIntoColumnJoules = 0.0, .postSurfaceTemperatureKelvin = initialTemperature};
    }

    const auto capacity = columnAtmosphere::computeColumnCrustThermalCapacity(columns, columnIndex);
    const double heatCapacity = capacity.heatCapacityJoulesPerKelvin;
    const double availableWithdrawal =
        columnAtmosphere::computeAvailableColumnCrustWithdrawalJoules(columns, columnIndex, capacity);
    if (!(heatCapacity > 0.0)) {
        return {.energyIntoColumnJoules = 0.0, .postSurfaceTemperatureKelvin = initialTemperature};
    }

    // Solve the strictly increasing 1D local column fusion energy balance:
    //   f(dT) = C_i * dT - max(L_f * (m_ice(T_0 + dT) - m_prior), -E_avail) = 0.
    // Because m_ice(T) is monotonically non-increasing in T, dT_far = E_0 / C_i is an exact opposite bracket endpoint;
    // on clamped plateaus f(dT_far) == 0 exits in 1 evaluation instead of 44 bisections.
    const double clampedInitialEnergy = std::max(rawInitialEnergy, -availableWithdrawal);
    const double zeroResidual = -clampedInitialEnergy;
    const double farDelta = clampedInitialEnergy / heatCapacity;
    const double farEnergy = std::max(evaluateEnergyAtDelta(farDelta), -availableWithdrawal);
    const double farResidual = heatCapacity * farDelta - farEnergy;
    const double residualTolerance = 1.0e-12 * heatCapacity * std::max(1.0, std::abs(farDelta));

    double convergedEnergy = farEnergy;
    if (std::abs(farResidual) > residualTolerance) {
        double lowerDelta = clampedInitialEnergy > 0.0 ? 0.0 : farDelta;
        double upperDelta = clampedInitialEnergy > 0.0 ? farDelta : 0.0;
        double lowerResidual = clampedInitialEnergy > 0.0 ? zeroResidual : farResidual;
        double upperResidual = clampedInitialEnergy > 0.0 ? farResidual : zeroResidual;
        if (lowerResidual > 0.0) {
            lowerDelta -= 1.0;
            lowerResidual =
                heatCapacity * lowerDelta - std::max(evaluateEnergyAtDelta(lowerDelta), -availableWithdrawal);
        }
        if (upperResidual < 0.0) {
            upperDelta += 1.0;
            upperResidual =
                heatCapacity * upperDelta - std::max(evaluateEnergyAtDelta(upperDelta), -availableWithdrawal);
        }
        const double convergedDelta = thermodynamics::solveMonotonicBracketedIllinoisRoot(
            lowerDelta, lowerResidual, upperDelta, upperResidual, 1.0e-11, residualTolerance, 44,
            [&](double trialDelta) noexcept -> double {
                return heatCapacity * trialDelta - std::max(evaluateEnergyAtDelta(trialDelta), -availableWithdrawal);
            });
        convergedEnergy = std::max(evaluateEnergyAtDelta(convergedDelta), -availableWithdrawal);
    }

    const double appliedEnergy = std::abs(convergedEnergy) > 1.0 ? convergedEnergy : 0.0;
    const double postTemperature = std::max(material::cosmicMicrowaveBackgroundTemperatureKelvin,
                                            initialTemperature + appliedEnergy / heatCapacity);
    return {.energyIntoColumnJoules = appliedEnergy, .postSurfaceTemperatureKelvin = postTemperature};
}

} // namespace

LocalSeaIceFusionSolution solveLocalCoupledSeaIceFusionEnergy(
    const planetColumns::PlanetColumns& columns, std::size_t chunkSize, std::size_t chunkCount,
    core::WorkQueue* workQueue, std::span<const double> oceanBasalHeatFluxWattsPerSquareMeter, double durationSeconds) {
    LocalSeaIceFusionSolution solution{};
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const bool hasPerColumnOceanBasalHeatFlux = oceanBasalHeatFluxWattsPerSquareMeter.size() == cellCount;
    solution.energyIntoColumnJoules.assign(cellCount, 0.0);

    const double initialMeanTemperature = planetColumns::computeSolidAngleWeightedMean(
        grid.cellSolidAnglesSteradians, columns.surfaceTemperatureKelvin, 288.0, workQueue);
    const double initialCirculation = math::evaluateSmoothStep(245.0, 275.0, initialMeanTemperature);
    solution.convergedOceanCirculation = initialCirculation;

    planetColumns::DeterministicChunkBuffer<LocalFusionChunkTotals> chunkBuffer(chunkCount);
    LocalFusionChunkTotals* chunkTotals = chunkBuffer.data();

    const auto evaluatePassAtCirculation = [&](double oceanCirculation,
                                               bool writePerColumnEnergies) -> LocalFusionChunkTotals {
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum solidAngleSum{};
                world::CompensatedSum initialTemperatureSum{};
                world::CompensatedSum postTemperatureSum{};
                world::CompensatedSum positiveEnergySum{};
                world::CompensatedSum netEnergySum{};
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
                    const double initialTemperature = columns.surfaceTemperatureKelvin[columnIndex];
                    const double area = std::max(grid.cellAreasSquareMeters[columnIndex], 0.0);
                    const double localOceanHeatFlux = hasPerColumnOceanBasalHeatFlux
                                                          ? oceanBasalHeatFluxWattsPerSquareMeter[columnIndex]
                                                          : temperatePolarOceanHeatFluxWattsPerSquareMeter;
                    const LocalColumnFusionOutcome outcome = solveSingleColumnSeaIceFusion(
                        columns, columnIndex, area, oceanCirculation, localOceanHeatFlux, durationSeconds);
                    if (writePerColumnEnergies) {
                        solution.energyIntoColumnJoules[columnIndex] = outcome.energyIntoColumnJoules;
                    }
                    world::accumulate(solidAngleSum, solidAngle);
                    world::accumulate(initialTemperatureSum, solidAngle * initialTemperature);
                    world::accumulate(postTemperatureSum, solidAngle * outcome.postSurfaceTemperatureKelvin);
                    if (outcome.energyIntoColumnJoules > 0.0) {
                        world::accumulate(positiveEnergySum, outcome.energyIntoColumnJoules);
                    }
                    world::accumulate(netEnergySum, outcome.energyIntoColumnJoules);
                }
                chunkTotals[chunkIndex] = LocalFusionChunkTotals{
                    .solidAngle = world::combined(solidAngleSum),
                    .weightedInitialTemperature = world::combined(initialTemperatureSum),
                    .weightedPostTemperature = world::combined(postTemperatureSum),
                    .positiveEnergySum = world::combined(positiveEnergySum),
                    .netEnergySum = world::combined(netEnergySum),
                };
            });

        world::CompensatedSum totalSolidAngle{}, totalInitialTemperature{}, totalPostTemperature{};
        world::CompensatedSum totalPositiveEnergy{}, totalNetEnergy{};
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            world::accumulate(totalSolidAngle, chunkTotals[chunkIndex].solidAngle);
            world::accumulate(totalInitialTemperature, chunkTotals[chunkIndex].weightedInitialTemperature);
            world::accumulate(totalPostTemperature, chunkTotals[chunkIndex].weightedPostTemperature);
            world::accumulate(totalPositiveEnergy, chunkTotals[chunkIndex].positiveEnergySum);
            world::accumulate(totalNetEnergy, chunkTotals[chunkIndex].netEnergySum);
        }
        return LocalFusionChunkTotals{
            .solidAngle = std::max(world::combined(totalSolidAngle), 1.0e-12),
            .weightedInitialTemperature = world::combined(totalInitialTemperature),
            .weightedPostTemperature = world::combined(totalPostTemperature),
            .positiveEnergySum = world::combined(totalPositiveEnergy),
            .netEnergySum = world::combined(totalNetEnergy),
        };
    };

    LocalFusionChunkTotals totals = evaluatePassAtCirculation(initialCirculation, true);
    const double postMeanTemperature = totals.weightedPostTemperature / totals.solidAngle;
    const double postCirculation = math::evaluateSmoothStep(245.0, 275.0, postMeanTemperature);
    if (std::abs(postCirculation - initialCirculation) > 1.0e-9) {
        const auto evaluateCirculationResidual = [&](double circulation) -> double {
            const LocalFusionChunkTotals passTotals = evaluatePassAtCirculation(circulation, false);
            const double meanTemperature = passTotals.weightedPostTemperature / passTotals.solidAngle;
            return circulation - math::evaluateSmoothStep(245.0, 275.0, meanTemperature);
        };
        const double initialResidual = initialCirculation - postCirculation;
        const double oppositeResidual = evaluateCirculationResidual(postCirculation);
        if (std::abs(oppositeResidual) <= 1.0e-11) {
            solution.convergedOceanCirculation = postCirculation;
        } else {
            const double lowerCirculation = std::min(initialCirculation, postCirculation);
            const double upperCirculation = std::max(initialCirculation, postCirculation);
            const double lowerResidual = (initialCirculation <= postCirculation) ? initialResidual : oppositeResidual;
            const double upperResidual = (initialCirculation <= postCirculation) ? oppositeResidual : initialResidual;
            solution.convergedOceanCirculation = thermodynamics::solveMonotonicBracketedIllinoisRoot(
                lowerCirculation, lowerResidual, upperCirculation, upperResidual, 1.0e-10, 1.0e-11, 32,
                evaluateCirculationResidual);
        }
        totals = evaluatePassAtCirculation(solution.convergedOceanCirculation, true);
    }

    // Cap aggregate positive freezing heat release so volatileAndAtmosphereInternalEnergyJoules remains strictly > 0.
    const double availableVolatileEnergy =
        std::max(0.0, columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules * (1.0 - 1.0e-12));
    if (totals.netEnergySum > availableVolatileEnergy && totals.positiveEnergySum > 0.0) {
        const double allowedPositiveEnergy =
            std::max(0.0, availableVolatileEnergy - (totals.netEnergySum - totals.positiveEnergySum));
        const double scale = std::clamp(allowedPositiveEnergy / totals.positiveEnergySum, 0.0, 1.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (solution.energyIntoColumnJoules[cellIndex] > 0.0) {
                solution.energyIntoColumnJoules[cellIndex] *= scale;
            }
        }
    }
    return solution;
}

} // namespace derivean::simulation::columnHydrosphere::detail
