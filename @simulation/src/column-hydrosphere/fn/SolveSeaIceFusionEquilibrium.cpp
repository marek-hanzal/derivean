#include "column-hydrosphere/fn/EvaluateColumnSeaIceInternal.hpp"

#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {
namespace {

struct SeaIcePrepassTotals {
    double solidAngle = 0.0;
    double weightedSurfaceTemperature = 0.0;
    double minimumSurfaceTemperature = std::numeric_limits<double>::infinity();
    double crustHeatCapacity = 0.0;
    double availableCrustWithdrawal = 0.0;
    double initialIceMass = 0.0;
};

} // namespace

ColumnSeaIceSample evaluateColumnSeaIceAtTemperature(double waterMassKilograms, double cellAreaSquareMeters,
                                                     bool molten, double surfaceTemperatureKelvin,
                                                     double basalHeatFluxWattsPerSquareMeter,
                                                     double temperateOceanCirculation,
                                                     double oceanBasalHeatFluxWattsPerSquareMeter) noexcept {
    if (!(waterMassKilograms > 0.0) || !(cellAreaSquareMeters > 0.0) || molten ||
        surfaceTemperatureKelvin >= seaIceFreezingOnsetTemperatureKelvin) {
        return {};
    }
    const double iceFraction =
        1.0 - math::evaluateSmoothStep(seaIceFullCoverTemperatureKelvin, seaIceFreezingOnsetTemperatureKelvin,
                                       surfaceTemperatureKelvin);
    const double freezingDeltaKelvin = std::max(0.0, seaIceFreezingOnsetTemperatureKelvin - surfaceTemperatureKelvin);
    const double basalHeatFlux =
        std::max(basalHeatFluxWattsPerSquareMeter, minimumGeothermalIceBaseHeatFluxWattsPerSquareMeter);
    const double localOceanHeatFlux = std::isfinite(oceanBasalHeatFluxWattsPerSquareMeter)
                                          ? std::max(0.0, oceanBasalHeatFluxWattsPerSquareMeter)
                                          : temperatePolarOceanHeatFluxWattsPerSquareMeter;
    const double effectiveBaseHeatFlux = basalHeatFlux + localOceanHeatFlux * temperateOceanCirculation;
    const double equilibriumThicknessMeters =
        (seaIceThermalConductivityWattsPerMeterKelvin * freezingDeltaKelvin) / effectiveBaseHeatFlux;
    const double targetIceMass =
        iceFraction * seaIceDensityKilogramsPerCubicMeter * cellAreaSquareMeters * equilibriumThicknessMeters;
    const double clampedIceMass = std::min(waterMassKilograms, std::max(0.0, targetIceMass));
    if (clampedIceMass > 0.0 && iceFraction > 0.0) {
        return ColumnSeaIceSample{.iceMassKilograms = clampedIceMass, .iceFraction = iceFraction};
    }
    return {};
}

double solveCoupledSeaIceFusionEnergyIntoCrust(const planetColumns::PlanetColumns& columns,
                                               double previousTotalSurfaceIceMassKilograms, std::size_t chunkSize,
                                               std::size_t chunkCount, core::WorkQueue* workQueue,
                                               std::span<const double> oceanBasalHeatFluxWattsPerSquareMeter) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const bool hasPerColumnOceanBasalHeatFlux = oceanBasalHeatFluxWattsPerSquareMeter.size() == cellCount;
    const double initialMeanTemperature = planetColumns::computeSolidAngleWeightedMean(
        grid.cellSolidAnglesSteradians, columns.surfaceTemperatureKelvin, 288.0, workQueue);
    const double initialOceanCirculation = math::evaluateSmoothStep(245.0, 275.0, initialMeanTemperature);

    planetColumns::DeterministicChunkBuffer<SeaIcePrepassTotals> chunkBuffer(chunkCount);
    SeaIcePrepassTotals* chunkTotals = chunkBuffer.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum solidAngleSum{};
            world::CompensatedSum weightedTemperatureSum{};
            world::CompensatedSum heatCapacitySum{};
            world::CompensatedSum withdrawalSum{};
            world::CompensatedSum iceMassSum{};
            double minimumTemperature = std::numeric_limits<double>::infinity();
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
                const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
                minimumTemperature = std::min(minimumTemperature, surfaceTemperature);
                world::accumulate(solidAngleSum, solidAngle);
                world::accumulate(weightedTemperatureSum, solidAngle * surfaceTemperature);
                const auto capacity = columnAtmosphere::computeColumnCrustThermalCapacity(columns, columnIndex);
                world::accumulate(heatCapacitySum, capacity.heatCapacityJoulesPerKelvin);
                world::accumulate(withdrawalSum, columnAtmosphere::computeAvailableColumnCrustWithdrawalJoules(
                                                     columns, columnIndex, capacity));
                const bool molten =
                    columns.surfaceLiquidFraction[columnIndex] > planetColumns::crustMeltPercolationThreshold;
                const double localOceanHeatFlux = hasPerColumnOceanBasalHeatFlux
                                                      ? oceanBasalHeatFluxWattsPerSquareMeter[columnIndex]
                                                      : temperatePolarOceanHeatFluxWattsPerSquareMeter;
                const auto sample = evaluateColumnSeaIceAtTemperature(
                    std::max(0.0, columns.waterMassKilograms[columnIndex]),
                    std::max(grid.cellAreasSquareMeters[columnIndex], 0.0), molten, surfaceTemperature,
                    columns.basalHeatFluxWattsPerSquareMeter[columnIndex], initialOceanCirculation, localOceanHeatFlux);
                world::accumulate(iceMassSum, sample.iceMassKilograms);
            }
            chunkTotals[chunkIndex] = SeaIcePrepassTotals{
                .solidAngle = world::combined(solidAngleSum),
                .weightedSurfaceTemperature = world::combined(weightedTemperatureSum),
                .minimumSurfaceTemperature = minimumTemperature,
                .crustHeatCapacity = world::combined(heatCapacitySum),
                .availableCrustWithdrawal = world::combined(withdrawalSum),
                .initialIceMass = world::combined(iceMassSum),
            };
        });

    world::CompensatedSum totalSolidAngleSum{};
    world::CompensatedSum totalWeightedTemperatureSum{};
    world::CompensatedSum totalHeatCapacitySum{};
    world::CompensatedSum totalWithdrawalSum{};
    world::CompensatedSum initialIceMassSum{};
    double minimumSurfaceTemperature = std::numeric_limits<double>::infinity();
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalSolidAngleSum, chunkTotals[chunkIndex].solidAngle);
        world::accumulate(totalWeightedTemperatureSum, chunkTotals[chunkIndex].weightedSurfaceTemperature);
        world::accumulate(totalHeatCapacitySum, chunkTotals[chunkIndex].crustHeatCapacity);
        world::accumulate(totalWithdrawalSum, chunkTotals[chunkIndex].availableCrustWithdrawal);
        world::accumulate(initialIceMassSum, chunkTotals[chunkIndex].initialIceMass);
        minimumSurfaceTemperature =
            std::min(minimumSurfaceTemperature, chunkTotals[chunkIndex].minimumSurfaceTemperature);
    }

    const double totalSolidAngle = std::max(world::combined(totalSolidAngleSum), 1.0e-12);
    const double meanTemperatureAtZero = world::combined(totalWeightedTemperatureSum) / totalSolidAngle;
    const double totalHeatCapacity = world::combined(totalHeatCapacitySum);
    const double availableWithdrawal = world::combined(totalWithdrawalSum);
    const double availableVolatileEnergy =
        std::max(0.0, columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules * (1.0 - 1.0e-12));
    const double clampedPreviousIce = std::max(0.0, previousTotalSurfaceIceMassKilograms);
    const double initialFusionEnergy =
        std::clamp((world::combined(initialIceMassSum) - clampedPreviousIce) * waterLatentHeatOfFusionJoulesPerKilogram,
                   -availableWithdrawal, availableVolatileEnergy);
    if (!(totalHeatCapacity > 0.0) || std::abs(initialFusionEnergy) <= 1.0) {
        return initialFusionEnergy;
    }

    // Solve the strictly monotonic 1D coupled fusion energy balance C_crust * dT - E_fusion(T0 + dT) = 0 via
    // bracketed bisection so steep Snowball ocean-heat transitions converge to a unique stable fixed point.
    double lowerDelta = 0.0;
    double upperDelta = 0.0;
    if (initialFusionEnergy > 0.0) {
        upperDelta = (initialFusionEnergy / totalHeatCapacity) + 1.0;
    } else {
        lowerDelta = (initialFusionEnergy / totalHeatCapacity) - 1.0;
    }

    std::vector<std::uint32_t> candidateCells;
    const double candidateUpperTemperature = seaIceFreezingOnsetTemperatureKelvin - lowerDelta;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const bool molten = columns.surfaceLiquidFraction[cellIndex] > planetColumns::crustMeltPercolationThreshold;
        if (!molten && columns.waterMassKilograms[cellIndex] > 0.0 &&
            columns.surfaceTemperatureKelvin[cellIndex] < candidateUpperTemperature) {
            candidateCells.push_back(cellIndex);
        }
    }

    const auto evaluateFusionEnergyAtDelta = [&](double deltaTemperatureKelvin) noexcept -> double {
        double shiftedMeanTemperature = meanTemperatureAtZero + deltaTemperatureKelvin;
        if (minimumSurfaceTemperature + deltaTemperatureKelvin < material::cosmicMicrowaveBackgroundTemperatureKelvin) {
            world::CompensatedSum shiftedWeightedSum{};
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const double clampedTemperature =
                    std::max(material::cosmicMicrowaveBackgroundTemperatureKelvin,
                             columns.surfaceTemperatureKelvin[cellIndex] + deltaTemperatureKelvin);
                world::accumulate(shiftedWeightedSum, grid.cellSolidAnglesSteradians[cellIndex] * clampedTemperature);
            }
            shiftedMeanTemperature = world::combined(shiftedWeightedSum) / totalSolidAngle;
        }
        const double oceanCirculation = math::evaluateSmoothStep(245.0, 275.0, shiftedMeanTemperature);
        world::CompensatedSum iceMassSum{};
        for (const std::uint32_t cellIndex : candidateCells) {
            const double shiftedTemperature =
                std::max(material::cosmicMicrowaveBackgroundTemperatureKelvin,
                         columns.surfaceTemperatureKelvin[cellIndex] + deltaTemperatureKelvin);
            const double localOceanHeatFlux = hasPerColumnOceanBasalHeatFlux
                                                  ? oceanBasalHeatFluxWattsPerSquareMeter[cellIndex]
                                                  : temperatePolarOceanHeatFluxWattsPerSquareMeter;
            const auto sample = evaluateColumnSeaIceAtTemperature(
                columns.waterMassKilograms[cellIndex], std::max(grid.cellAreasSquareMeters[cellIndex], 0.0), false,
                shiftedTemperature, columns.basalHeatFluxWattsPerSquareMeter[cellIndex], oceanCirculation,
                localOceanHeatFlux);
            world::accumulate(iceMassSum, sample.iceMassKilograms);
        }
        const double rawEnergy =
            (world::combined(iceMassSum) - clampedPreviousIce) * waterLatentHeatOfFusionJoulesPerKilogram;
        return std::clamp(rawEnergy, -availableWithdrawal, availableVolatileEnergy);
    };

    for (int iteration = 0; iteration < 48; ++iteration) {
        const double midpointDelta = 0.5 * (lowerDelta + upperDelta);
        const double residual = totalHeatCapacity * midpointDelta - evaluateFusionEnergyAtDelta(midpointDelta);
        if (residual >= 0.0) {
            upperDelta = midpointDelta;
        } else {
            lowerDelta = midpointDelta;
        }
        if ((upperDelta - lowerDelta) <= 1.0e-10) {
            break;
        }
    }
    return evaluateFusionEnergyAtDelta(0.5 * (lowerDelta + upperDelta));
}

} // namespace derivean::simulation::columnHydrosphere::detail
