#pragma once

#include "crustal-tectonics/schema/FaultRegime.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::planetPointOfInterest {

struct ColumnSurfaceSample {
    core::Vector3Double unitDirection{};
    double elevationMeters = 0.0;
    double temperatureKelvin = 0.0;
    double surfaceSolidusTemperatureKelvin = 0.0;
    double ironFraction = 0.0;
    double liquidFraction = 0.0;
    double gravityMetersPerSecondSquared = 0.0;
    simulation::crustalTectonics::FaultRegime faultRegime = simulation::crustalTectonics::FaultRegime::none;
    double faultDipRadians = 0.0;
    double deviatoricStressPascals = 0.0;
    double yieldStressPascals = 0.0;
    double volcanicEruptionRateMetersPerSecond = 0.0;
    double convectiveHeatFluxWattsPerSquareMeter = 0.0;
    double cumulativeVolcanicVolumeCubicMeters = 0.0;
    double volcanicVentTemperatureKelvin = 0.0;
    core::Vector3Double volcanicVentDirectionUnit{};
    double cumulativeThrustUpliftMeters = 0.0;
    double cumulativeRiftSubsidenceMeters = 0.0;
    double accumulatedPlasticStrain = 0.0;
};

struct ColumnSurfaceStatistics {
    std::vector<ColumnSurfaceSample> samples;
    bool hasTectonics = false;
    bool hasMorphologyMemory = false;
    double meanElevationMeters = 0.0;
    double elevationStandardDeviationMeters = 0.0;
    double elevationSpanMeters = 0.0;
    double meanTemperatureKelvin = 0.0;
    double temperatureStandardDeviationKelvin = 0.0;
    double temperatureSpanKelvin = 0.0;
    double minimumTemperatureKelvin = 0.0;
    double minimumGravityMetersPerSecondSquared = 0.0;
    double maximumGravityMetersPerSecondSquared = 0.0;
    double minimumIronFraction = 0.0;
    double maximumIronFraction = 0.0;
    double maximumHeatFluxWattsPerSquareMeter = 0.0;
    std::uint32_t highestGravityColumn = 0U;
    std::uint32_t lowestGravityColumn = 0U;
    std::uint32_t highestIronColumn = 0U;
    std::uint32_t coldestColumn = 0U;
    std::uint32_t highestHeatFluxColumn = 0U;
};

[[nodiscard]] inline ColumnSurfaceStatistics collectColumnSurfaceStatistics(const planetRun::Snapshot& snapshot) {
    ColumnSurfaceStatistics statistics{};
    const auto& matter = *snapshot.sample->matter;
    const auto& grid = *matter.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    statistics.samples.resize(columnCount);
    statistics.hasTectonics = snapshot.tectonicSurface && snapshot.tectonicSurface->columns.size() == columnCount;
    const auto* morphology = snapshot.sample->continuation.morphologyMemory.get();
    statistics.hasMorphologyMemory = morphology != nullptr && morphology->columns.size() == columnCount;

    double elevationSum = 0.0;
    double temperatureSum = 0.0;
    double minimumElevation = std::numeric_limits<double>::infinity();
    double maximumElevation = -std::numeric_limits<double>::infinity();
    double minimumTemperature = std::numeric_limits<double>::infinity();
    double maximumTemperature = -std::numeric_limits<double>::infinity();
    double minimumGravity = std::numeric_limits<double>::infinity();
    double maximumGravity = -std::numeric_limits<double>::infinity();
    double minimumIron = std::numeric_limits<double>::infinity();
    double maximumIron = -std::numeric_limits<double>::infinity();

    const auto componentLaws = simulation::thermodynamics::defaultComponentLaws();
    const std::uint32_t radialLayerCount = matter.fields->radialLayerCount;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const auto properties = surfaceExplorer::readSurfaceColumnProperties(snapshot, column);
        auto& sample = statistics.samples[column];
        sample.unitDirection = grid.cellDirections[column];
        sample.elevationMeters = properties.elevationMeters;
        sample.temperatureKelvin = properties.temperatureKelvin;
        if (radialLayerCount > 0U) {
            const std::uint32_t surfaceCell = world::surfaceCellIndex(column, radialLayerCount);
            if (surfaceCell < snapshot.material.size()) {
                const auto& surfaceState = snapshot.material.at(surfaceCell);
                double weightedSolidus = 0.0;
                double totalMass = 0.0;
                for (const auto& phase : surfaceState.components) {
                    const auto* equation =
                        simulation::thermodynamics::findMaterialEquationOfState(componentLaws, phase.component);
                    const double speciesMass = phase.solidMassKilograms + phase.liquidMassKilograms;
                    if (equation != nullptr && speciesMass > 0.0) {
                        weightedSolidus += speciesMass * simulation::thermodynamics::solidusTemperatureKelvin(
                                                             *equation, surfaceState.pressurePascals);
                        totalMass += speciesMass;
                    }
                }
                if (totalMass > 0.0) {
                    sample.surfaceSolidusTemperatureKelvin = weightedSolidus / totalMass;
                }
            }
        }
        sample.ironFraction = properties.ironFraction;
        sample.liquidFraction = properties.liquidFraction;
        sample.gravityMetersPerSecondSquared = properties.gravityMetersPerSecondSquared;
        if (statistics.hasTectonics) {
            const auto& diagnostic = snapshot.tectonicSurface->columns[column];
            sample.faultRegime = diagnostic.faultRegime;
            sample.faultDipRadians = diagnostic.faultDipRadians;
            sample.deviatoricStressPascals = diagnostic.deviatoricStressPascals;
            sample.yieldStressPascals = diagnostic.yieldStressPascals;
            sample.volcanicEruptionRateMetersPerSecond = diagnostic.volcanicEruptionRateMetersPerSecond;
            sample.convectiveHeatFluxWattsPerSquareMeter = diagnostic.convectiveHeatFluxWattsPerSquareMeter;
        }
        if (statistics.hasMorphologyMemory && morphology != nullptr) {
            const auto& memory = morphology->columns[column];
            sample.cumulativeVolcanicVolumeCubicMeters = memory.cumulativeVolcanicVolumeCubicMeters;
            sample.volcanicVentTemperatureKelvin = memory.volcanicVentTemperatureKelvin;
            sample.volcanicVentDirectionUnit = core::computeVectorLength(memory.volcanicVentDirectionUnit) > 0.5
                                                   ? memory.volcanicVentDirectionUnit
                                                   : sample.unitDirection;
            sample.cumulativeThrustUpliftMeters = memory.cumulativeThrustUpliftMeters;
            sample.cumulativeRiftSubsidenceMeters = memory.cumulativeRiftSubsidenceMeters;
            sample.accumulatedPlasticStrain = memory.accumulatedPlasticStrain;
        } else {
            sample.volcanicVentDirectionUnit = sample.unitDirection;
        }
        elevationSum += sample.elevationMeters;
        temperatureSum += sample.temperatureKelvin;
        minimumElevation = std::min(minimumElevation, sample.elevationMeters);
        maximumElevation = std::max(maximumElevation, sample.elevationMeters);
        if (sample.temperatureKelvin < minimumTemperature) {
            minimumTemperature = sample.temperatureKelvin;
            statistics.coldestColumn = column;
        }
        maximumTemperature = std::max(maximumTemperature, sample.temperatureKelvin);
        if (sample.gravityMetersPerSecondSquared > maximumGravity) {
            maximumGravity = sample.gravityMetersPerSecondSquared;
            statistics.highestGravityColumn = column;
        }
        if (sample.gravityMetersPerSecondSquared < minimumGravity) {
            minimumGravity = sample.gravityMetersPerSecondSquared;
            statistics.lowestGravityColumn = column;
        }
        if (sample.ironFraction > maximumIron) {
            maximumIron = sample.ironFraction;
            statistics.highestIronColumn = column;
        }
        minimumIron = std::min(minimumIron, sample.ironFraction);
        if (sample.convectiveHeatFluxWattsPerSquareMeter > statistics.maximumHeatFluxWattsPerSquareMeter) {
            statistics.maximumHeatFluxWattsPerSquareMeter = sample.convectiveHeatFluxWattsPerSquareMeter;
            statistics.highestHeatFluxColumn = column;
        }
    }

    const double divisor = static_cast<double>(std::max(columnCount, 1U));
    statistics.meanElevationMeters = elevationSum / divisor;
    statistics.meanTemperatureKelvin = temperatureSum / divisor;
    statistics.elevationSpanMeters = std::max(0.0, maximumElevation - minimumElevation);
    statistics.temperatureSpanKelvin = std::max(0.0, maximumTemperature - minimumTemperature);
    statistics.minimumTemperatureKelvin = minimumTemperature;
    statistics.minimumGravityMetersPerSecondSquared = minimumGravity;
    statistics.maximumGravityMetersPerSecondSquared = maximumGravity;
    statistics.minimumIronFraction = minimumIron;
    statistics.maximumIronFraction = maximumIron;

    double elevationVariance = 0.0;
    double temperatureVariance = 0.0;
    for (const auto& sample : statistics.samples) {
        const double deltaElevation = sample.elevationMeters - statistics.meanElevationMeters;
        const double deltaTemperature = sample.temperatureKelvin - statistics.meanTemperatureKelvin;
        elevationVariance += deltaElevation * deltaElevation;
        temperatureVariance += deltaTemperature * deltaTemperature;
    }
    statistics.elevationStandardDeviationMeters = std::sqrt(elevationVariance / divisor);
    statistics.temperatureStandardDeviationKelvin = std::sqrt(temperatureVariance / divisor);
    return statistics;
}

} // namespace derivean::engine::planetPointOfInterest
