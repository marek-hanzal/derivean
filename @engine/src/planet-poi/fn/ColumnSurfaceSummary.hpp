#pragma once
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/schema/FaultRegime.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "planet-poi/fn/AggregateCrustalColumnSummary.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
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
    core::Vector3Double activeConduitDirectionUnit{};
    double cumulativeThrustUpliftMeters = 0.0;
    double cumulativeRiftSubsidenceMeters = 0.0;
    double accumulatedPlasticStrain = 0.0;
    double crustalSurfacePeakElevationMeters = 0.0;
    double crustalThicknessMeters = 0.0;
    double crustalSurfaceEmplacedFluidThicknessMeters = 0.0;
    double crustalSurfaceSkinTemperatureKelvin = 0.0;
    double crustalSurfaceFluidHeatFluxWattsPerSquareMeter = 0.0;
    double crustalSurfaceActiveConduitTemperatureKelvin = 0.0;
    std::uint8_t dominantCrustalSpeciesKey = 0U;
};

struct ColumnSurfaceStatistics {
    std::vector<ColumnSurfaceSample> samples;
    bool hasTectonics = false;
    bool hasMorphologyMemory = false;
    bool hasCrustalSurface = false;
    double crustalPlatenessMetric = 0.0;
    double crustalRigidInteriorAreaFraction = 0.0;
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
    const auto* crustalSurface =
        snapshot.crustalSurface ? snapshot.crustalSurface.get() : snapshot.sample->continuation.crustalSurface.get();
    std::shared_ptr<const simulation::sphericalMultigrid::MantleToSurfaceGridMapping> surfaceMapping;
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> surfaceGrid;
    if (crustalSurface != nullptr && crustalSurface->cellCount > 0U &&
        crustalSurface->mantleSubdivisionLevel == grid.subdivisionLevel) {
        surfaceMapping = simulation::sphericalMultigrid::acquireMantleToSurfaceGridMapping(
            crustalSurface->mantleSubdivisionLevel, crustalSurface->subdivisionLevel);
        const auto hierarchy =
            simulation::sphericalMultigrid::acquireSphericalGridHierarchy(crustalSurface->subdivisionLevel);
        surfaceGrid = (hierarchy && !hierarchy->gridsByLevel.empty()) ? hierarchy->gridsByLevel.back() : nullptr;
        if (surfaceMapping && surfaceMapping->mantleColumnCount == columnCount) {
            statistics.hasCrustalSurface = true;
            statistics.crustalPlatenessMetric = crustalSurface->platenessMetric;
            statistics.crustalRigidInteriorAreaFraction = crustalSurface->rigidInteriorAreaFraction;
        }
    }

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
    const auto speciesPropertyLookup = simulation::crustalSurface::buildSpeciesPropertyLookup(componentLaws);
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
        sample.activeConduitDirectionUnit = sample.unitDirection;
        if (statistics.hasMorphologyMemory && morphology != nullptr) {
            const auto& memory = morphology->columns[column];
            sample.cumulativeVolcanicVolumeCubicMeters = memory.cumulativeVolcanicVolumeCubicMeters;
            sample.cumulativeThrustUpliftMeters = memory.cumulativeThrustUpliftMeters;
            sample.cumulativeRiftSubsidenceMeters = memory.cumulativeRiftSubsidenceMeters;
            sample.accumulatedPlasticStrain = memory.accumulatedPlasticStrain;
        }
        if (statistics.hasCrustalSurface && crustalSurface != nullptr && surfaceMapping) {
            const auto aggregated = aggregateCrustalColumnSummary(*crustalSurface, *surfaceMapping, surfaceGrid.get(),
                                                                  speciesPropertyLookup, column,
                                                                  sample.temperatureKelvin, sample.unitDirection);
            if (aggregated.valid) {
                sample.crustalSurfacePeakElevationMeters = aggregated.peakElevationMeters;
                sample.crustalThicknessMeters = aggregated.meanCrustalThicknessMeters;
                sample.crustalSurfaceEmplacedFluidThicknessMeters = aggregated.maximumEmplacedFluidThicknessMeters;
                sample.crustalSurfaceSkinTemperatureKelvin = aggregated.maximumSkinTemperatureKelvin;
                sample.crustalSurfaceFluidHeatFluxWattsPerSquareMeter =
                    aggregated.maximumFluidHeatFluxWattsPerSquareMeter;
                sample.crustalSurfaceActiveConduitTemperatureKelvin = aggregated.maximumActiveConduitTemperatureKelvin;
                sample.activeConduitDirectionUnit = aggregated.activeConduitDirectionUnit;
                sample.dominantCrustalSpeciesKey = aggregated.dominantCrustalSpeciesKey;
            }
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
        elevationVariance += (sample.elevationMeters - statistics.meanElevationMeters) *
                             (sample.elevationMeters - statistics.meanElevationMeters);
        temperatureVariance += (sample.temperatureKelvin - statistics.meanTemperatureKelvin) *
                               (sample.temperatureKelvin - statistics.meanTemperatureKelvin);
    }
    statistics.elevationStandardDeviationMeters = std::sqrt(elevationVariance / divisor);
    statistics.temperatureStandardDeviationKelvin = std::sqrt(temperatureVariance / divisor);
    return statistics;
}
} // namespace derivean::engine::planetPointOfInterest
