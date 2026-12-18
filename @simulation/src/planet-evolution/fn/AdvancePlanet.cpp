#include "planet-evolution/fn/AdvancePlanet.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/EvolveCrustalSurface.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-evolution/fn/VerifyPlanetStep.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "surface-flow/fn/EvolvePlanetSurfaceFlow.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <limits>
#include <utility>

namespace derivean::simulation::planetEvolution {
namespace {

thermalEvolution::ThermalEnergyLedger unchangedEnergy(const world::MaterialFields& fields) {
    world::CompensatedSum energy{};
    for (const double value : fields.internalEnergyJoules) {
        world::accumulate(energy, value);
    }
    return {.initialTotalInternalEnergyJoules = world::combined(energy),
            .finalTotalInternalEnergyJoules = world::combined(energy)};
}

} // namespace

std::expected<PlanetStepResult, std::string> advancePlanet(const world::MaterialFields& fields,
                                                           std::span<const thermodynamics::ThermodynamicState> states,
                                                           const time::PhysicalInterval& interval,
                                                           const PlanetStepInputs& inputs) {
    if (interval.durationSeconds <= time::ExactSeconds{0}) {
        return std::unexpected("Planet step requires a positive physical duration");
    }
    if (!fields.grid || world::cellCount(fields) == 0U || states.size() != world::cellCount(fields)) {
        return std::unexpected("Planet step requires matching committed matter and thermodynamic states");
    }
    if (fields.revision == std::numeric_limits<std::uint64_t>::max()) {
        return std::unexpected("Matter revision exhausted");
    }
    if (!planetInitialization::isValidPhysicsStageValue(static_cast<std::uint8_t>(inputs.physicsStage))) {
        return std::unexpected("Invalid planet physics stage");
    }
    if (inputs.historyLedger && !inputs.historyLedger->hasActiveCandidate()) {
        return std::unexpected("Planet step requires an open history candidate");
    }
    const auto& cancellation = inputs.cancellation;
    if (cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    const auto stage = inputs.physicsStage;
    const bool thermalActive = planetInitialization::isThermalEvolutionEnabled(stage);
    const bool convectionActive = planetInitialization::isMantleConvectionEnabled(stage);
    auto thermalConfiguration = thermalEvolution::makeDefaultThermalStepConfiguration();
    thermalConfiguration.enableMagmaOceanConvectiveTransport = convectionActive;
    const time::PhysicalInterval firstHalf{interval.beginSeconds, interval.durationSeconds / 2U};
    const time::PhysicalInterval secondHalf{interval.beginSeconds + firstHalf.durationSeconds,
                                            interval.durationSeconds - firstHalf.durationSeconds};
    PlanetStepResult result{};
    auto& planet = result.planet;

    // Settle before cooling can lock the initial melt. Only the thermal operator uses half intervals.
    const world::MaterialFields* tectonicFields = &fields;
    auto tectonicStates = states;
    if (thermalActive) {
        auto radialConfiguration = radialMechanics::makeDefaultRadialMechanicsConfiguration();
        radialConfiguration.enableBuoyancySettling = convectionActive;
        radialConfiguration.enableTidalPotential = true;
        radialConfiguration.enableHydrostaticEquilibrium = true;
        auto radial = radialMechanics::evolveRadialMechanics(fields, states, interval, laws, radialConfiguration,
                                                             cancellation, inputs.workQueue);
        if (!radial) {
            return std::unexpected("Radial mechanics: " + radial.error());
        }
        result.radialLedger = radial->ledger;
        if (cancellation.stop_requested()) {
            return std::unexpected("Planet calculation cancelled");
        }
        auto first = thermalEvolution::evolveThermalState(radial->fields, radial->states, firstHalf, laws,
                                                          thermalConfiguration, cancellation, inputs.workQueue);
        if (!first) {
            return std::unexpected("First thermal half: " + first.error());
        }
        result.firstHalfThermalLedger = first->ledger;
        planet.fields = std::move(first->fields);
        planet.states = std::move(first->states);
        tectonicFields = &planet.fields;
        tectonicStates = planet.states;
    } else {
        result.firstHalfThermalLedger = unchangedEnergy(fields);
    }

    if (cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }
    auto tectonicsConfiguration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    tectonicsConfiguration.physicsStage = stage;
    auto tectonics = crustalTectonics::evolveConvectionAndTectonics(
        *tectonicFields, tectonicStates, interval, laws, tectonicsConfiguration, cancellation, inputs.workQueue,
        inputs.priorMorphologyMemory, inputs.priorCrustalSurface, inputs.historyLedger, inputs.historyRunIdentifier,
        inputs.historyPublishSequence);
    if (!tectonics) {
        return std::unexpected("Convection and tectonics: " + tectonics.error());
    }
    planet = std::move(*tectonics);

    if (cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }
    if (planetInitialization::isPrimaryMeltEnabled(stage)) {
        auto surface = surfaceFlow::evolvePlanetSurfaceFlow(planet.fields, planet.states, interval, cancellation,
                                                            inputs.workQueue);
        if (!surface) {
            return std::unexpected("Surface flow: " + surface.error());
        }
        result.surfaceFlowLedger = surface->ledger;
        planet.fields = std::move(surface->fields);
        planet.states = std::move(surface->states);
    }

    if (cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }
    if (thermalActive) {
        auto second = thermalEvolution::evolveThermalState(planet.fields, planet.states, secondHalf, laws,
                                                           thermalConfiguration, cancellation, inputs.workQueue);
        if (!second) {
            return std::unexpected("Second thermal half: " + second.error());
        }
        result.secondHalfThermalLedger = second->ledger;
        planet.fields = std::move(second->fields);
        planet.states = std::move(second->states);
    } else {
        result.secondHalfThermalLedger = unchangedEnergy(planet.fields);
    }

    const auto revision = fields.revision + 1U;
    planet.fields.revision = revision;
    planet.surfaceState.revision = revision;
    planet.morphologyMemory.revision = revision;
    planet.crustalSurface.revision = revision;
    if (auto balance = verifyPlanetStep(fields, result); !balance) {
        return std::unexpected(std::move(balance.error()));
    }

    // The next step and every observer must see the same post-cooling surface.
    const auto previous = inputs.priorColumnSkinTemperaturesKelvin;
    if (!thermalActive && previous.size() == fields.grid->totalCellCount) {
        result.columnSkinTemperaturesKelvin.assign(previous.begin(), previous.end());
    } else {
        result.columnSkinTemperaturesKelvin = thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
            planet.fields, planet.states, laws, interval.beginSeconds + interval.durationSeconds, thermalConfiguration,
            inputs.workQueue);
        if (thermalActive) {
            const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
            result.columnSkinTemperaturesKelvin = crustalSurface::refreshSurfaceSkinTemperaturesAndAggregateColumns(
                result.columnSkinTemperaturesKelvin, planet.crustalSurface, &lookup, inputs.workQueue);
        }
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }
    return result;
}

} // namespace derivean::simulation::planetEvolution
