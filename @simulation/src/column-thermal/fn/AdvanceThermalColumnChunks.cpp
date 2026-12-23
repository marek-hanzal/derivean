#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"

#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnThermal::detail {
namespace {

void accumulateCompensatedEnergy(double& totalJoules, double& compensationJoules, double incrementJoules) noexcept {
    const double nextTotal = totalJoules + incrementJoules;
    if (std::abs(totalJoules) >= std::abs(incrementJoules)) {
        compensationJoules += (totalJoules - nextTotal) + incrementJoules;
    } else {
        compensationJoules += (incrementJoules - nextTotal) + totalJoules;
    }
    totalJoules = nextTotal;
}

} // namespace

std::expected<double, std::string> advanceThermalColumnSubstep(
    planetColumns::PlanetColumns& columns, ThermalEvolutionContext& context, const ThermalSubstepForcing& substep,
    std::vector<double>& latitudeFactors, std::size_t chunkSize, std::span<ColumnThermalTotals> chunkTotals,
    std::stop_token cancellation, core::WorkQueue* workQueue) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Column thermal evolution cancelled");
    }

    const auto& grid = *columns.grid;
    const std::uint32_t count = columns.columnCount();
    const double coreTemperatureSubstepStart = columns.core.temperatureKelvin;
    double substepGreenhouseBlanketing = 1.0;
    double substepInfraredOpticalDepth = 0.0;
    double substepAtmosphericShortwaveAlbedo = 0.0;
    if (context.atmosphereActive) {
        const auto radiative = columnAtmosphere::evaluateAtmosphericRadiativeProperties(
            columns.atmosphere, columns.parameters.surfaceGravityMetersPerSecondSquared,
            context.currentMeanSurfaceTemperatureKelvin, context.meanBareBondAlbedo,
            context.totalSpatialSurfaceWaterMassKilograms);
        substepGreenhouseBlanketing = radiative.greenhouseBlanketingFactor;
        substepInfraredOpticalDepth = radiative.infraredOpticalDepth;
        substepAtmosphericShortwaveAlbedo = radiative.atmosphericShortwaveAlbedo;
        if (!columns.parameters.uniformInsolationControl &&
            std::abs(radiative.meridionalHeatTransportFactor - context.currentMeridionalHeatTransportFactor) > 0.02) {
            context.currentMeridionalHeatTransportFactor = radiative.meridionalHeatTransportFactor;
            computeNormalizedLatitudeInsolationFactors(grid, false, context.currentMeridionalHeatTransportFactor,
                                                       latitudeFactors);
        }
    }
    const double* latitudeFactorData = latitudeFactors.empty() ? nullptr : latitudeFactors.data();

    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum radiatedSum{};
            world::CompensatedSum solarSum{};
            world::CompensatedSum radiogenicSum{};
            world::CompensatedSum coreExtractedSum{};
            world::CompensatedSum weightedTemperatureSum{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                if (cancellation.stop_requested()) {
                    return;
                }
                const double latitudeFactor = latitudeFactorData != nullptr ? latitudeFactorData[columnIndex] : 1.0;
                const ColumnThermalTotals columnTotals = evolveSingleThermalColumnSubstep(
                    columns, static_cast<std::uint32_t>(columnIndex), context.totalSolidAngle,
                    context.coreAreaSquareMeters, context.coreBoundaryLayerThicknessMeters, context.mantleDepthMeters,
                    coreTemperatureSubstepStart, latitudeFactor, substepGreenhouseBlanketing,
                    substepInfraredOpticalDepth, substepAtmosphericShortwaveAlbedo, context.atmosphereActive, substep);
                world::accumulate(radiatedSum, columnTotals.radiatedEnergyJoules);
                world::accumulate(solarSum, columnTotals.solarInputEnergyJoules);
                world::accumulate(radiogenicSum, columnTotals.radiogenicHeatJoules);
                world::accumulate(coreExtractedSum, columnTotals.coreHeatExtractedJoules);
                world::accumulate(weightedTemperatureSum, columnTotals.weightedSurfaceTemperature);
            }
            chunkTotals[chunkIndex] = ColumnThermalTotals{
                .radiatedEnergyJoules = world::combined(radiatedSum),
                .solarInputEnergyJoules = world::combined(solarSum),
                .radiogenicHeatJoules = world::combined(radiogenicSum),
                .coreHeatExtractedJoules = world::combined(coreExtractedSum),
                .weightedSurfaceTemperature = world::combined(weightedTemperatureSum),
            };
        });
    if (cancellation.stop_requested()) {
        return std::unexpected("Column thermal evolution cancelled");
    }

    world::CompensatedSum radiatedSum{};
    world::CompensatedSum solarSum{};
    world::CompensatedSum radiogenicSum{};
    world::CompensatedSum coreExtractedSum{};
    world::CompensatedSum weightedTemperatureSum{};
    for (const auto& chunk : chunkTotals) {
        world::accumulate(radiatedSum, chunk.radiatedEnergyJoules);
        world::accumulate(solarSum, chunk.solarInputEnergyJoules);
        world::accumulate(radiogenicSum, chunk.radiogenicHeatJoules);
        world::accumulate(coreExtractedSum, chunk.coreHeatExtractedJoules);
        world::accumulate(weightedTemperatureSum, chunk.weightedSurfaceTemperature);
    }
    columns.core.internalEnergyJoules -= world::combined(coreExtractedSum);
    columns.core.temperatureKelvin =
        columns.core.internalEnergyJoules / std::max(context.coreHeatCapacityJoulesPerKelvin, 1.0);
    accumulateCompensatedEnergy(columns.cumulativeRadiatedEnergyJoules,
                                columns.cumulativeRadiatedEnergyCompensationJoules, world::combined(radiatedSum));
    accumulateCompensatedEnergy(columns.cumulativeSolarInputEnergyJoules,
                                columns.cumulativeSolarInputEnergyCompensationJoules, world::combined(solarSum));
    accumulateCompensatedEnergy(columns.cumulativeRadiogenicHeatJoules,
                                columns.cumulativeRadiogenicHeatCompensationJoules, world::combined(radiogenicSum));
    context.currentMeanSurfaceTemperatureKelvin = world::combined(weightedTemperatureSum) / context.totalSolidAngle;
    return substepGreenhouseBlanketing;
}

} // namespace derivean::simulation::columnThermal::detail
