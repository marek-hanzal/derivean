#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "surface-flow/fn/EvaluateSurfaceFlowMixture.hpp"
#include "surface-flow/fn/EvolvePlanetSurfaceFlow.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test {
namespace {

using namespace surfaceFlow;

double sumSpeciesMass(const world::MaterialFields& fields, std::uint32_t componentKey) {
    world::CompensatedSum total{};
    for (const auto& entry : fields.components) {
        if (entry.component == componentKey) {
            world::accumulate(total, entry.kilograms);
        }
    }
    return world::combined(total);
}

double sumInternalEnergy(const world::MaterialFields& fields) {
    world::CompensatedSum total{};
    for (double value : fields.internalEnergyJoules) {
        world::accumulate(total, value);
    }
    return world::combined(total);
}

void checkGlobalMoltenPlanetSurfaceFlow(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initialConfiguration{};
    initialConfiguration.seed = 42U;
    initialConfiguration.subdivisionLevel = 2U; // 162 columns
    initialConfiguration.radialLayerCount = 4U;
    initialConfiguration.potentialTemperatureKelvin = 3200.0; // Hot molten global magma ocean
    initialConfiguration.mixingAmplitude = 0.08;

    auto planet = planetInitialization::initializePlanet(initialConfiguration);
    requireSimulationCondition(failures, planet.has_value(), "Molten test planet initializes cleanly");
    if (!planet) {
        return;
    }

    const auto& initialFields = *planet->matter->fields;
    const double initialIron = sumSpeciesMass(initialFields, thermodynamics::ironComponent);
    const double initialSilicate = sumSpeciesMass(initialFields, thermodynamics::forsteriteComponent);
    const double initialEnergy = sumInternalEnergy(initialFields);

    const time::PhysicalInterval deepStep{
        time::ExactSeconds{0},
        time::ExactSeconds{static_cast<std::int64_t>(1000.0 * chronology::secondsPerJulianYear)},
    };
    core::WorkQueue oneThread(1U);
    core::WorkQueue fourThreads(4U);

    const auto oneResult = evolvePlanetSurfaceFlow(initialFields, planet->material, deepStep, {}, &oneThread);
    const auto fourResult = evolvePlanetSurfaceFlow(initialFields, planet->material, deepStep, {}, &fourThreads);
    requireSimulationCondition(failures, oneResult.has_value() && fourResult.has_value(),
                               "Global Voronoi planet surface flow succeeds on 1T and 4T");
    if (!oneResult || !fourResult) {
        return;
    }

    const double finalIron = sumSpeciesMass(oneResult->fields, thermodynamics::ironComponent);
    const double finalSilicate = sumSpeciesMass(oneResult->fields, thermodynamics::forsteriteComponent);
    const double ironRelativeError = std::abs(finalIron - initialIron) / std::max(initialIron, 1.0);
    const double silicateRelativeError = std::abs(finalSilicate - initialSilicate) / std::max(initialSilicate, 1.0);
    const double energyChange = sumInternalEnergy(oneResult->fields) - initialEnergy;
    const double energyBalanceResidual = std::abs(energyChange - oneResult->ledger.viscousDissipationEnergyJoules) /
                                         std::max({std::abs(initialEnergy), 1.0});

    double maximumRadiusShiftMeters = 0.0;
    for (std::size_t columnIndex = 0U; columnIndex < initialFields.surfaceRadiusMeters.size(); ++columnIndex) {
        maximumRadiusShiftMeters =
            std::max(maximumRadiusShiftMeters, std::abs(oneResult->fields.surfaceRadiusMeters[columnIndex] -
                                                        initialFields.surfaceRadiusMeters[columnIndex]));
    }

    if (currentTest.verbose) {
        std::printf("  [global-voronoi-flow] maxRadiusShift=%.2f m ironErr=%.3e silErr=%.3e "
                    "energyRes=%.3e viscousHeat=%.3e J\n",
                    maximumRadiusShiftMeters, ironRelativeError, silicateRelativeError, energyBalanceResidual,
                    oneResult->ledger.viscousDissipationEnergyJoules);
    }
    requireSimulationCondition(failures, maximumRadiusShiftMeters > 1.0,
                               "Molten Voronoi magma ocean redistributes surface topography toward equipotential");
    requireSimulationCondition(failures, ironRelativeError < 1.0e-13 && silicateRelativeError < 1.0e-13,
                               "Global Voronoi surface flow conserves iron and silicate mass to < 1e-13");
    requireSimulationCondition(failures, energyBalanceResidual < 1.0e-12,
                               "Global Voronoi surface flow conserves internal energy + viscous heating");
    requireSimulationCondition(failures,
                               oneResult->fields.surfaceRadiusMeters == fourResult->fields.surfaceRadiusMeters &&
                                   oneResult->fields.internalEnergyJoules == fourResult->fields.internalEnergyJoules &&
                                   oneResult->fields.components == fourResult->fields.components,
                               "Global Voronoi surface flow is 100% bitwise identical across 1T and 4T");
}

void checkFrozenPlanetZeroFlow(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initialConfiguration{};
    initialConfiguration.seed = 7U;
    initialConfiguration.subdivisionLevel = 1U;
    initialConfiguration.radialLayerCount = 3U;
    initialConfiguration.potentialTemperatureKelvin = 600.0; // Completely frozen solid rock surface (~336 K)
    initialConfiguration.mixingAmplitude = 0.05;

    auto planet = planetInitialization::initializePlanet(initialConfiguration);
    requireSimulationCondition(failures, planet.has_value(), "Frozen test planet initializes cleanly");
    if (!planet) {
        return;
    }

    const time::PhysicalInterval step{time::ExactSeconds{0}, time::ExactSeconds{3600}};
    const auto result = evolvePlanetSurfaceFlow(*planet->matter->fields, planet->material, step);
    requireSimulationCondition(failures, result.has_value(), "Frozen planet surface flow succeeds");
    if (!result) {
        return;
    }
    requireSimulationCondition(failures,
                               result->fields.surfaceRadiusMeters == planet->matter->fields->surfaceRadiusMeters &&
                                   result->ledger.linearSolverIterations == 0U &&
                                   result->ledger.viscousDissipationEnergyJoules == 0.0,
                               "Frozen planet produces zero spurious lateral surface flow");
}

void checkSubPercolationMushZeroFlow(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initialConfiguration{};
    initialConfiguration.seed = 42U;
    initialConfiguration.subdivisionLevel = 1U;
    initialConfiguration.radialLayerCount = 8U;
    // Choose potential temperature and mixing amplitude placing every surface column inside partial melt strictly
    // below the Costa et al. (2009) crystal-packing volume-fraction percolation threshold (~0.40) across the full
    // 7-octave perturbation field while preserving lateral topographic/thermal gradients.
    initialConfiguration.potentialTemperatureKelvin = 2000.0;
    initialConfiguration.mixingAmplitude = 0.012;

    auto planet = planetInitialization::initializePlanet(initialConfiguration);
    requireSimulationCondition(failures, planet.has_value(), "Sub-percolation mush test planet initializes cleanly");
    if (!planet) {
        return;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    const auto& fields = *planet->matter->fields;
    double maximumSurfaceLiquidVolumeFraction = 0.0;
    double minimumSurfaceLiquidVolumeFraction = 1.0;
    double minimumPercolationMargin = 1.0;
    bool allMixturesEvaluated = true;
    for (std::uint32_t column = 0U; column < fields.grid->totalCellCount; ++column) {
        const std::uint32_t topCell = world::surfaceCellIndex(column, fields.radialLayerCount);
        const auto mixture = evaluateSurfaceFlowMixture(planet->material[topCell], laws);
        if (!mixture || !(mixture->totalVolumeCubicMeters > 0.0)) {
            allMixturesEvaluated = false;
            continue;
        }
        const double liquidVolumeFraction = mixture->liquidVolumeCubicMeters / mixture->totalVolumeCubicMeters;
        maximumSurfaceLiquidVolumeFraction = std::max(maximumSurfaceLiquidVolumeFraction, liquidVolumeFraction);
        minimumSurfaceLiquidVolumeFraction = std::min(minimumSurfaceLiquidVolumeFraction, liquidVolumeFraction);
        minimumPercolationMargin =
            std::min(minimumPercolationMargin, mixture->meltPercolationThreshold - liquidVolumeFraction);
    }
    if (currentTest.verbose) {
        std::printf("  [sub-percolation-mush] liquidVolumeFraction=[%.4f, %.4f] minMarginBelowThreshold=%.4f\n",
                    minimumSurfaceLiquidVolumeFraction, maximumSurfaceLiquidVolumeFraction, minimumPercolationMargin);
    }
    requireSimulationCondition(
        failures, allMixturesEvaluated && minimumSurfaceLiquidVolumeFraction > 0.01 && minimumPercolationMargin > 0.0,
        "Sub-percolation mush fixture has nonzero melt strictly below component volume-fraction percolation lock");

    const time::PhysicalInterval oneMegayear{
        time::ExactSeconds{0},
        time::ExactSeconds{static_cast<std::int64_t>(1'000'000.0 * chronology::secondsPerJulianYear)},
    };
    const auto result = evolvePlanetSurfaceFlow(fields, planet->material, oneMegayear);
    requireSimulationCondition(failures, result.has_value(), "Sub-percolation mush surface flow succeeds");
    if (!result) {
        return;
    }
    requireSimulationCondition(failures,
                               result->fields.surfaceRadiusMeters == fields.surfaceRadiusMeters &&
                                   result->ledger.linearSolverIterations == 0U &&
                                   result->ledger.viscousDissipationEnergyJoules == 0.0,
                               "Locked crystalline mush below meltPercolationThreshold has zero global surface flow");
}

} // namespace

int runSurfaceFlowIntegrationTests() {
    int failures = 0;
    checkGlobalMoltenPlanetSurfaceFlow(failures);
    checkFrozenPlanetZeroFlow(failures);
    checkSubPercolationMushZeroFlow(failures);
    return failures;
}

} // namespace derivean::simulation::test
