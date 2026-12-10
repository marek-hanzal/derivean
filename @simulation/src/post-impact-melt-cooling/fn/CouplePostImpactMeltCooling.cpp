#include "post-impact-melt-cooling/fn/CouplePostImpactMeltCooling.hpp"

#include "mixture-radial-cooling/fn/EquilibrateCoolingShell.hpp"
#include "post-impact-covered-melt/fn/ControlPostImpactCoveredMeltFlow.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "post-impact-pressure-phase/fn/ReadPostImpactSilicatePhase.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::postImpact {
namespace {

// First-order splitting samples the fast acoustic release at four fixed physical offsets.
constexpr unsigned releaseSubsteps = 4U;

[[nodiscard]] double releaseElapsed(const PostImpactMeltCoolingEvent& event, unsigned checkpoint) noexcept {
    return event.flow.durationSeconds * (static_cast<double>(checkpoint) / releaseSubsteps);
}

[[nodiscard]] double preparedMassTowardSecond(const PostImpactMeltCoolingPlan& plan,
                                              const PostImpactCoveredMeltFlow& flow) noexcept {
    return -plan.preparedFirstCellMassFraction * std::min(flow.layer.massesKilograms[0], flow.layer.massesKilograms[1]);
}

[[nodiscard]] double shellEnthalpy(const PostImpactPlanetSession& session, const RegionalCoolingFrame& frame,
                                   std::size_t region, std::size_t shell) noexcept {
    return session.initialEnthalpy[region][shell] +
           frame.columns[region].shells[shell].enthalpyChangeJoulesPerSquareMeter;
}

[[nodiscard]] bool exchangeThroughWetShell(const PostImpactPlanetSession& session, RegionalCoolingFrame& frame,
                                           PostImpactMeltCoolingEvent& event, double netMass) {
    const auto& grid = postImpactPlanetGrid();
    const auto& regions = event.flow.layer.regions;
    const auto index = event.shellIndex;
    const auto& reference = session.setup.shells[index];
    const double liquidus = readPostImpactSilicatePhase(reference).liquidusKelvin;
    for (const auto region : regions) {
        if (frame.columns[region].shells[index].equilibrium.temperatureKelvin < liquidus) {
            return false;
        }
    }
    const double transferredMass = netMass - event.netMassTowardSecondKilograms;
    const std::size_t donor = transferredMass >= 0.0 ? 0U : 1U;
    const double donorMassPerSquareMeter =
        event.loadedShells[donor][index].constituentsPerSquareMeter.front().massKilograms;
    if (std::abs(transferredMass) >= donorMassPerSquareMeter * grid.cellAreasSquareMeters[regions[donor]]) {
        return false;
    }
    const double transferredEnthalpy =
        transferredMass * (shellEnthalpy(session, frame, regions[donor], index) / donorMassPerSquareMeter);

    std::array<mixtureRadialCooling::MixtureCoolingShell, 2> updatedGeometry;
    std::array<mixtureRadialCooling::CompactMixtureCoolingShell, 2> updatedState;
    for (std::size_t side = 0; side < regions.size(); ++side) {
        const auto region = regions[side];
        const double signedInverseArea = (side == 0 ? -1.0 : 1.0) / grid.cellAreasSquareMeters[region];
        auto geometry = reference;
        auto& massPerSquareMeter = geometry.constituentsPerSquareMeter.front().massKilograms;
        const double massScale = 1.0 + netMass * signedInverseArea / massPerSquareMeter;
        massPerSquareMeter *= massScale;
        geometry.liquidEquilibriumReference.enthalpyJoulesPerSquareMeter *= massScale;
        geometry.liquidEquilibriumReference.heatCapacityJoulesPerSquareMeterKelvin *= massScale;
        auto shell = frame.columns[region].shells[index];
        shell.enthalpyChangeJoulesPerSquareMeter += transferredEnthalpy * signedInverseArea;
        const auto equilibrium = mixtureRadialCooling::equilibrateCoolingShell(
            session.setup.enthalpyTable, geometry,
            session.initialEnthalpy[region][index] + shell.enthalpyChangeJoulesPerSquareMeter,
            shell.equilibrium.upperEnthalpyKnotIndex);
        if (!equilibrium || equilibrium->temperatureKelvin < liquidus) {
            return false;
        }
        shell.equilibrium = *equilibrium;
        updatedGeometry[side] = std::move(geometry);
        updatedState[side] = shell;
    }
    for (std::size_t side = 0; side < regions.size(); ++side) {
        event.loadedShells[side][index] = std::move(updatedGeometry[side]);
        frame.columns[regions[side]].shells[index] = updatedState[side];
    }
    event.netMassTowardSecondKilograms = netMass;
    event.netEnthalpyTowardSecondJoules += transferredEnthalpy;
    return true;
}

} // namespace

std::span<const mixtureRadialCooling::MixtureCoolingShell> readRegionalCoolingShells(
    const PostImpactPlanetSession& session, std::size_t region) noexcept {
    if (const auto& event = session.meltCoolingEvent; event && event->netMassTowardSecondKilograms != 0.0) {
        const auto& regions = event->flow.layer.regions;
        if (region == regions[0]) {
            return event->loadedShells[0];
        }
        if (region == regions[1]) {
            return event->loadedShells[1];
        }
    }
    return session.setup.shells;
}

std::optional<time::SimulationClock> nextPostImpactMeltCoolingCheckpoint(
    const PostImpactPlanetSession& session) noexcept {
    if (!session.meltCoolingPlan) {
        return std::nullopt;
    }
    const auto& startClock = session.meltCoolingPlan->startClock;
    const auto& event = session.meltCoolingEvent;
    if (!event) {
        return startClock;
    }
    if (event->checkpoints > releaseSubsteps) {
        return std::nullopt;
    }
    return time::advanceSimulationClock(startClock, releaseElapsed(*event, event->checkpoints));
}

bool couplePostImpactMeltCooling(PostImpactPlanetSession& session, RegionalCoolingFrame& frame,
                                 const std::optional<PostImpactCoveredMeltLayer>& initialLayer) {
    const auto& plan = *session.meltCoolingPlan;
    if (!session.meltCoolingEvent) {
        if (!initialLayer || initialLayer->referencePressureDifferencePascals != 0.0) {
            return false;
        }
        const auto flow = startPostImpactCoveredMeltFlow(*initialLayer, plan.preparedFirstCellMassFraction);
        const double startAge = time::toApproximateTotalSeconds(plan.startClock);
        const double ageSpacing = std::nextafter(startAge, std::numeric_limits<double>::infinity()) - startAge;
        if (!flow || flow->durationSeconds / releaseSubsteps <= ageSpacing) {
            return false;
        }
        const auto& referenceShells = session.setup.shells;
        const auto shell =
            std::ranges::lower_bound(referenceShells, initialLayer->deepDepthMeters, {},
                                     &mixtureRadialCooling::MixtureCoolingShell::inwardBoundaryDepthMeters);
        if (shell == referenceShells.end() || shell->inwardBoundaryDepthMeters != initialLayer->deepDepthMeters) {
            return false;
        }
        PostImpactMeltCoolingEvent event{
            *flow, static_cast<std::size_t>(shell - referenceShells.begin()), {referenceShells, referenceShells}};
        if (!exchangeThroughWetShell(session, frame, event, preparedMassTowardSecond(plan, *flow))) {
            return false;
        }
        event.checkpoints = 1U;
        session.meltCoolingEvent = std::move(event);
        return true;
    }

    auto& event = *session.meltCoolingEvent;
    auto next = event.flow;
    if (!advancePostImpactCoveredMeltFlow(next,
                                          releaseElapsed(event, event.checkpoints) - next.accepted.elapsedSeconds)) {
        return false;
    }
    const double netMass = preparedMassTowardSecond(plan, next) + next.accepted.transferredMassKilograms;
    if (!exchangeThroughWetShell(session, frame, event, netMass)) {
        return false;
    }
    event.flow = next;
    ++event.checkpoints;
    return true;
}

PostImpactMeltCoolingReading readPostImpactMeltCooling(const PostImpactPlanetSession& session,
                                                       const RegionalCoolingFrame& frame) noexcept {
    const auto& event = *session.meltCoolingEvent;
    const auto& layer = event.flow.layer;
    const auto& state = event.flow.accepted;
    const auto& grid = postImpactPlanetGrid();
    const auto& startClock = session.meltCoolingPlan->startClock;
    const double startAge = time::toApproximateTotalSeconds(startClock);
    const double finishAge =
        time::toApproximateTotalSeconds(time::advanceSimulationClock(startClock, event.flow.durationSeconds));
    const bool complete = event.checkpoints > releaseSubsteps;
    PostImpactMeltCoolingReading result{
        layer.regions,
        {},
        {},
        startAge,
        finishAge,
        event.flow.durationSeconds,
        event.netMassTowardSecondKilograms,
        event.netEnthalpyTowardSecondJoules,
        event.flow.initial.compressionEnergyJoules + event.flow.initial.coverGravitationalEnergyJoules,
        state.compressionEnergyJoules,
        complete ? 0.0 : state.kineticEnergyJoules,
        complete ? state.kineticEnergyJoules : 0.0,
        complete ? layer.referenceDensityKilogramsPerCubicMeter * layer.crossSectionSquareMeters *
                       layer.centerDistanceMeters * state.faceVelocityMetersPerSecond
                 : 0.0,
        complete,
        layer.edgeIndex,
        state.pressureAnomaliesPascals,
        state.coverDisplacementsMeters,
        state.coverGravitationalEnergyJoules};
    for (std::size_t side = 0; side < layer.regions.size(); ++side) {
        const auto region = layer.regions[side];
        const double area = grid.cellAreasSquareMeters[region];
        result.massesKilograms[side] = area * readRegionalCoolingShells(session, region)[event.shellIndex]
                                                  .constituentsPerSquareMeter.front()
                                                  .massKilograms;
        result.enthalpiesJoules[side] = area * shellEnthalpy(session, frame, region, event.shellIndex);
    }
    return result;
}

} // namespace derivean::simulation::postImpact
