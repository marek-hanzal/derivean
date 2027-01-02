#include "surface-thermal-cycle/fn/EvaluateSurfaceThermalCycleFromRelief.hpp"

#include "column-climate/fn/EvaluateEnvironmentalLapseRate.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-thermal-cycle/constant/SurfaceThermalCycleConstants.hpp"
#include "surface-thermal-cycle/fn/EvaluateSurfaceThermalCycle.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::surfaceThermalCycle {
namespace {

constexpr std::size_t maximumRegionalFluidSearchCells = 96U;

[[nodiscard]] double computeMatteAlbedoLuminance(const glm::vec3& linearAlbedoRgb) noexcept {
    const double luminance = 0.2126 * static_cast<double>(linearAlbedoRgb.r) +
                             0.7152 * static_cast<double>(linearAlbedoRgb.g) +
                             0.0722 * static_cast<double>(linearAlbedoRgb.b);
    return std::isfinite(luminance) ? std::clamp(luminance, 0.04, 0.90) : 0.25;
}

[[nodiscard]] bool containsVisitedCell(const std::array<std::uint32_t, maximumRegionalFluidSearchCells>& visitedCells,
                                       std::size_t visitedCount, std::uint32_t candidateCell) noexcept {
    for (std::size_t index = 0U; index < visitedCount; ++index) {
        if (visitedCells[index] == candidateCell) {
            return true;
        }
    }
    return false;
}

} // namespace

double evaluateRegionalSurfaceFluidAreaFraction(const surfaceExplorer::PlanetarySurfaceRelief& planetaryRelief,
                                                std::uint32_t nearestColumnIndex) noexcept {
    if (!planetaryRelief.grid || nearestColumnIndex >= planetaryRelief.grid->totalCellCount) {
        return 0.0;
    }
    const auto& grid = *planetaryRelief.grid;
    const auto& waterDepths = planetaryRelief.hydrosphere.cellWaterDepthMeters;
    if (waterDepths.size() != grid.totalCellCount) {
        return 0.0;
    }
    const auto& iceFractions = planetaryRelief.hydrosphere.cellSurfaceIceFraction;
    const bool hasIceField = iceFractions.size() == grid.totalCellCount;
    const double planetRadiusMeters = std::max(
        planetaryRelief.referenceRadiusMeters > 0.0 ? planetaryRelief.referenceRadiusMeters : grid.planetRadiusMeters,
        1.0);
    const double maximumArcRadians =
        (regionalSurfaceFluidAdvectionLengthMeters * regionalSurfaceFluidSearchRadiusMultiplier) / planetRadiusMeters;
    const double minimumCenterDot = std::cos(std::min(maximumArcRadians, std::numbers::pi));
    const core::Vector3Double originDirection = grid.cellDirections[nearestColumnIndex];

    std::array<std::uint32_t, maximumRegionalFluidSearchCells> queueCells{};
    std::size_t queueHead = 0U;
    std::size_t queueTail = 0U;
    queueCells[queueTail++] = nearestColumnIndex;

    double totalWeight = 0.0;
    double fluidWeight = 0.0;
    while (queueHead < queueTail) {
        const std::uint32_t cellIndex = queueCells[queueHead++];
        const double centerDot =
            std::clamp(core::computeDotProduct(originDirection, grid.cellDirections[cellIndex]), -1.0, 1.0);
        const double greatCircleMeters = std::acos(centerDot) * planetRadiusMeters;
        const double kernelWeight = std::exp(-greatCircleMeters / regionalSurfaceFluidAdvectionLengthMeters) *
                                    std::max(grid.cellSolidAnglesSteradians[cellIndex], 1.0e-12);
        const double depthMeters = std::max(0.0, static_cast<double>(waterDepths[cellIndex]));
        const double iceFraction =
            hasIceField ? std::clamp(static_cast<double>(iceFractions[cellIndex]), 0.0, 1.0) : 0.0;
        const double openFluidWeight =
            simulation::math::evaluateSmoothStep(0.0, regionalSurfaceFluidDeepWaterThresholdMeters, depthMeters) *
            (1.0 - regionalSurfaceFluidSeaIceReductionFraction * iceFraction);
        totalWeight += kernelWeight;
        fluidWeight += kernelWeight * openFluidWeight;

        const std::uint8_t neighborCount = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[cellIndex], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount && queueTail < maximumRegionalFluidSearchCells; ++slot) {
            const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
            if (neighborIndex >= grid.totalCellCount || containsVisitedCell(queueCells, queueTail, neighborIndex)) {
                continue;
            }
            if (core::computeDotProduct(originDirection, grid.cellDirections[neighborIndex]) >= minimumCenterDot) {
                queueCells[queueTail++] = neighborIndex;
            }
        }
    }
    return totalWeight > 0.0 ? std::clamp(fluidWeight / totalWeight, 0.0, 1.0) : 0.0;
}

SurfaceThermalCycleState evaluateSurfaceThermalCycleFromRelief(
    const surfaceExplorer::SurfaceRelief& relief, const core::Vector3Double& surfaceDirectionUnit,
    const SurfaceThermalCycleContext& context, std::optional<double> sampledAnnualMeanTemperatureKelvin,
    std::optional<double> sampledSurfaceFluidDepthMeters, std::optional<double> sampledSurfaceIceFraction,
    std::optional<double> sampledSurfaceSilicateMeltFraction) noexcept {
    SurfaceThermalCycleInputs inputs{};
    inputs.surfaceDirectionUnit = surfaceDirectionUnit;
    inputs.astronomy = context.astronomy;
    inputs.orbitalPeriodSeconds = context.orbitalPeriodSeconds;
    inputs.solarEclipseVisibleFraction = context.solarEclipseVisibleFraction;

    if (relief.planetaryCells && surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief.planetaryCells)) {
        const auto& planetary = *relief.planetaryCells;
        const auto& grid = *planetary.grid;
        const std::uint32_t columnIndex = world::voronoiSphere::locateVoronoiCell(grid, surfaceDirectionUnit);
        const std::size_t cellIndex = static_cast<std::size_t>(columnIndex);

        const double cellTemperature = cellIndex < planetary.cellSurfaceTemperaturesKelvin.size()
                                           ? static_cast<double>(planetary.cellSurfaceTemperaturesKelvin[cellIndex])
                                           : 288.15;
        inputs.annualMeanSurfaceTemperatureKelvin =
            sampledAnnualMeanTemperatureKelvin.value_or(cellTemperature > 0.0 ? cellTemperature : 288.15);
        inputs.surfaceFluidDepthMeters = sampledSurfaceFluidDepthMeters.value_or(
            cellIndex < planetary.hydrosphere.cellWaterDepthMeters.size()
                ? static_cast<double>(planetary.hydrosphere.cellWaterDepthMeters[cellIndex])
                : 0.0);
        inputs.surfaceIceCoverFraction = sampledSurfaceIceFraction.value_or(
            cellIndex < planetary.hydrosphere.cellSurfaceIceFraction.size()
                ? static_cast<double>(planetary.hydrosphere.cellSurfaceIceFraction[cellIndex])
                : 0.0);
        inputs.surfaceSilicateMeltFraction = sampledSurfaceSilicateMeltFraction.value_or(
            cellIndex < planetary.cellLiquidMassFractions.size()
                ? static_cast<double>(planetary.cellLiquidMassFractions[cellIndex])
                : 0.0);
        if (cellIndex < planetary.cellMatteAlbedoRgb.size()) {
            inputs.surfaceBondAlbedo = computeMatteAlbedoLuminance(planetary.cellMatteAlbedoRgb[cellIndex]);
        }
        inputs.regionalSurfaceFluidAreaFraction = evaluateRegionalSurfaceFluidAreaFraction(planetary, columnIndex);
        inputs.surfaceGravityMetersPerSecondSquared = planetary.hydrosphere.surfaceGravityMetersPerSecondSquared;

        const auto& processFields = planetary.processFields;
        inputs.atmosphereActive = processFields.valid && processFields.hasAtmosphere;
        inputs.environmentalLapseRateKelvinPerMeter =
            surfaceExplorer::resolveSurfaceEnvironmentalLapseRateKelvinPerMeter(
                inputs.atmosphereActive, processFields.environmentalLapseRateKelvinPerMeter);
        if (cellIndex < processFields.cellVegetationBiomassKilogramsPerSquareMeter.size()) {
            const double vegetationCarbon = std::max(
                0.0, static_cast<double>(processFields.cellVegetationBiomassKilogramsPerSquareMeter[cellIndex]));
            inputs.canopyCoverFraction = simulation::math::evaluateSmoothStep(0.05, 8.0, vegetationCarbon);
        }
        if (processFields.sourceColumns != nullptr) {
            const auto& columns = *processFields.sourceColumns;
            inputs.atmosphereActive =
                columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
            inputs.surfaceGravityMetersPerSecondSquared = columns.parameters.surfaceGravityMetersPerSecondSquared;
            if (inputs.atmosphereActive) {
                inputs.surfacePressurePascals = columns.atmosphere.surfacePressurePascals;
                inputs.atmosphericSpecificHeatJoulesPerKilogramKelvin =
                    simulation::columnClimate::computeAtmosphericMixtureSpecificHeatJoulesPerKilogramKelvin(
                        columns.atmosphere);
                inputs.greenhouseBlanketingFactor = std::max(columns.atmosphere.greenhouseBlanketingFactor, 1.0);
                inputs.waterVaporPartialPressurePascals =
                    std::max(0.0, columns.atmosphere.waterVaporPartialPressurePascals);
                const AtmosphericRadiativeForcing atmosphericForcing = evaluateAtmosphericRadiativeForcing(
                    columns.atmosphere, inputs.surfaceGravityMetersPerSecondSquared, true);
                inputs.cloudCoverFraction = atmosphericForcing.cloudCoverFraction;
                inputs.surfaceSolarTransmittance = atmosphericForcing.surfaceSolarTransmittance;
                inputs.atmosphericMoistureSupplyFraction = atmosphericForcing.atmosphericMoistureSupplyFraction;
            }
            if (cellIndex < columns.columnCount()) {
                const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                if (cellIndex < columns.crustalPoreFluidMassKilograms.size()) {
                    const double poreDepthMeters =
                        columns.crustalPoreFluidMassKilograms[cellIndex] /
                        (cellArea * simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter);
                    inputs.poreMoistureFraction = simulation::math::evaluateSmoothStep(0.0, 4.0, poreDepthMeters);
                }
                if (cellIndex < columns.surfaceIceMassKilograms.size() && inputs.surfaceFluidDepthMeters < 0.05) {
                    inputs.snowMassKilogramsPerSquareMeter =
                        std::max(0.0, columns.surfaceIceMassKilograms[cellIndex] / cellArea);
                }
            }
        }
    } else {
        inputs.annualMeanSurfaceTemperatureKelvin = sampledAnnualMeanTemperatureKelvin.value_or(288.15);
        inputs.surfaceFluidDepthMeters = sampledSurfaceFluidDepthMeters.value_or(0.0);
        inputs.surfaceIceCoverFraction = sampledSurfaceIceFraction.value_or(0.0);
        inputs.surfaceSilicateMeltFraction = sampledSurfaceSilicateMeltFraction.value_or(0.0);
    }

    if (context.cloudCoverFractionOverride.has_value()) {
        inputs.cloudCoverFraction = *context.cloudCoverFractionOverride;
    }
    if (context.surfaceSolarTransmittanceOverride.has_value()) {
        inputs.surfaceSolarTransmittance = *context.surfaceSolarTransmittanceOverride;
    }
    return evaluateSurfaceThermalCycle(inputs);
}

} // namespace derivean::engine::surfaceThermalCycle
