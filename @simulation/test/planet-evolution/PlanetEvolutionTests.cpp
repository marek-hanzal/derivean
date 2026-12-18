#include "SimulationTestSupport.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "planet-evolution/fn/AdvancePlanet.hpp"
#include "planet-evolution/fn/InitializePlanetSurface.hpp"
#include "planet-evolution/fn/VerifyPlanetStep.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::test {

int runPlanetEvolutionTests() {
    int failures = 0;
    planetInitialization::PlanetInitializationConfiguration configuration{};
    configuration.subdivisionLevel = world::voronoiSphere::fixturePlanetarySubdivisionLevel;
    const auto initialized = planetInitialization::initializePlanet(configuration);
    requireSimulationCondition(failures, initialized.has_value(), "Seed 42 initializes for direct planet step");
    if (!initialized) {
        return failures;
    }
    const auto& fields = *initialized->matter->fields;
    const auto& states = initialized->material;
    const auto surface = planetEvolution::initializePlanetSurface(fields, states);
    requireSimulationCondition(failures, surface.has_value(), "Initial skin and crust share the same material");
    if (!surface) {
        return failures;
    }

    const auto boundary = time::deepTimeBoundary(0U, 4568U).value();
    const auto interval = time::prepareDeepTimeSample(boundary).value().physical;
    std::stop_source cancellation;
    planetEvolution::PlanetStepInputs inputs{
        .physicsStage = planetInitialization::PhysicsStage::PureThermalCooling,
        .cancellation = cancellation.get_token(),
        .priorCrustalSurface = &surface->crustalSurface,
        .priorColumnSkinTemperaturesKelvin = surface->columnSkinTemperaturesKelvin,
    };
    auto step = planetEvolution::advancePlanet(fields, states, interval, inputs);
    requireSimulationCondition(failures, step.has_value(), step ? "1 Myr cooling step accepted" : step.error().c_str());
    if (!step) {
        return failures;
    }
    const auto& planet = step->planet;
    const auto& crust = planet.crustalSurface;
    const auto revision = fields.revision + 1U;
    requireSimulationCondition(failures,
                               planet.fields.revision == revision && crust.revision == revision &&
                                   planet.morphologyMemory.revision == revision &&
                                   planet.surfaceState.revision == revision,
                               "One physical step advances all continuation revisions once");
    requireSimulationCondition(failures,
                               step->firstHalfThermalLedger.substepCount > 0U &&
                                   step->secondHalfThermalLedger.substepCount > 0U &&
                                   step->surfaceFlowLedger.substepCount == 0U,
                               "Thermal stage runs both halves with no surface transport");

    // With no surface discharge, each fine cell samples the final column temperatures directly.
    const auto columns = thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
        planet.fields, planet.states, thermodynamics::defaultComponentLaws(),
        interval.beginSeconds + interval.durationSeconds, thermalEvolution::makeDefaultThermalStepConfiguration());
    const auto mapping =
        sphericalMultigrid::acquireMantleToSurfaceGridMapping(crust.mantleSubdivisionLevel, crust.subdivisionLevel);
    if (!mapping || crust.cellCount == 0U || crust.surfaceSkinTemperatureKelvin.size() != crust.cellCount ||
        mapping->mantleColumnCount != columns.size()) {
        requireSimulationCondition(failures, false, "Missing final surface mapping");
        return failures;
    }
    double maximumErrorKelvin = 0.0;
    double maximumTemperatureKelvin = 0.0;
    for (std::size_t cell = 0; cell < crust.cellCount; ++cell) {
        const auto& indices = mapping->barycentricMantleColumns[cell];
        const auto& weights = mapping->barycentricMantleWeights[cell];
        double expectedKelvin = 0.0;
        for (std::size_t vertex = 0; vertex < 3U; ++vertex) {
            expectedKelvin += weights[vertex] * columns[indices[vertex]];
        }
        const double errorKelvin = std::abs(crust.surfaceSkinTemperatureKelvin[cell] - expectedKelvin);
        if (!std::isfinite(errorKelvin)) {
            requireSimulationCondition(failures, false, "Nonfinite skin temperature after cooling");
            return failures;
        }
        maximumErrorKelvin = std::max(maximumErrorKelvin, errorKelvin);
        maximumTemperatureKelvin = std::max(maximumTemperatureKelvin, expectedKelvin);
    }
    // The fine surface stores a float. Allow one relative rounding unit at the hottest cell.
    requireSimulationNear(failures, "Seed 42, 42 columns, 1 Myr, maximum post-cooling skin error", maximumErrorKelvin,
                          0.0, std::numeric_limits<float>::epsilon() * maximumTemperatureKelvin, "K");

    // Opposite injected residuals of the initial inventory's magnitude cancel exactly at the endpoint.
    const double injectedJoules = step->firstHalfThermalLedger.initialTotalInternalEnergyJoules;
    step->firstHalfThermalLedger.balanceResidualJoules = injectedJoules;
    step->secondHalfThermalLedger.balanceResidualJoules = -injectedJoules;
    requireSimulationCondition(failures, !planetEvolution::verifyPlanetStep(fields, *step),
                               "Opposite thermal errors reject the full interval");
    history::CausalHistoryLedger ledger;
    inputs.historyLedger = &ledger;
    requireSimulationCondition(failures, !planetEvolution::advancePlanet(fields, states, interval, inputs),
                               "Direct step cannot publish events outside a history candidate");
    ledger.beginCandidate();
    cancellation.request_stop();
    requireSimulationCondition(failures, !planetEvolution::advancePlanet(fields, states, interval, inputs),
                               "Cancelled direct step returns no candidate");
    ledger.rollbackCandidate();
    return failures;
}

} // namespace derivean::simulation::test
