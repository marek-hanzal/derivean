#include "post-impact-lid-load/fn/MeasurePostImpactLidBoundaryLoad.hpp"
#include "post-impact-lid-strain/fn/BuildPostImpactLidStrainProfile.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"

#include "cooling-schedule/fn/SampleCoolingSchedule.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "mixture-radial-cooling/fn/AdvanceMixtureRadialCooling.hpp"
#include "post-impact-convection/fn/PreparePostImpactConvection.hpp"
#include "post-impact-cooling/fn/BuildPostImpactCoolingSetup.hpp"
#include "post-impact-cooling/fn/MeasurePostImpactSolidDepth.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "post-impact-planet-heat/fn/ExchangePostImpactPlanetHeat.hpp"
#include "post-impact-planet-initial-state/fn/BuildPostImpactPlanetInitialState.hpp"
#include "post-impact-planet-insolation/fn/ComputePostImpactInsolation.hpp"
#include "post-impact-relief/fn/MeasurePostImpactLidVolumeChange.hpp"

#include <cmath>
#include <utility>

namespace derivean::simulation::postImpact {

namespace {

[[nodiscard]] bool advancePlanetTrial(PostImpactPlanetSession& session, const RegionalCoolingFrame& current,
    RegionalCoolingFrame& trial, double stepSeconds, ParallelExecutor executor, std::stop_token stop) {
    const auto& grid = postImpactPlanetGrid();
    std::array<std::optional<double>, postImpactPlanetRegionCount> transferredHeat{};
    auto advanceRegion = [&](std::size_t region, std::size_t workerSlot) noexcept {
        if (stop.stop_requested()) return;
        auto& column = trial.columns[region];
        column = current.columns[region];
        const auto heat = gatherPostImpactPlanetHeat(grid, session.adjacency, session.setup, current, column,
            session.initialEnthalpy[region], region, stepSeconds);
        if (!heat) return;
        preparePostImpactConvection(session.setup.shells, column.shells, column.surfaceTemperatureKelvin);
        const auto temperature = mixtureRadialCooling::advanceMixtureRadialCooling(session.setup.enthalpyTable,
            session.setup.shells, column.shells, session.scratch[workerSlot], session.initialEnthalpy[region],
            session.setup.surfaceResistance, bareSurfaceEmissivity, stepSeconds, session.insolation[region]);
        if (!temperature) return;
        column.surfaceTemperatureKelvin = *temperature;
        transferredHeat[region] = *heat;
    };
    // Size reusable trial storage before workers take ownership of their disjoint columns.
    for (auto& column : trial.columns) column.shells.resize(session.setup.shells.size());
    if (executor.dispatch) {
        executor.dispatch(executor.context, trial.columns.size(), [](void* context, std::size_t item, std::size_t slot) noexcept {
            (*static_cast<decltype(advanceRegion)*>(context))(item, slot);
        }, &advanceRegion);
    } else {
        for (std::size_t region = 0; region < trial.columns.size(); ++region) advanceRegion(region, 0U);
    }
    trial.radiatedEnergyJoules = current.radiatedEnergyJoules;
    trial.transferredHeatFromWarmRegionsJoules = current.transferredHeatFromWarmRegionsJoules;
    for (std::size_t region = 0; region < trial.columns.size(); ++region) {
        if (!transferredHeat[region]) return false;
        const double radiation = material::computeRadiativeHeatFluxWattsPerSquareMeter(
            bareSurfaceEmissivity, trial.columns[region].surfaceTemperatureKelvin, 0.0);
        trial.radiatedEnergyJoules += radiation * grid.cellAreasSquareMeters[region] * stepSeconds;
        trial.transferredHeatFromWarmRegionsJoules += *transferredHeat[region];
    }
    return true;
}

[[nodiscard]] PostImpactPlanetCooling measurePlanetCooling(PostImpactPlanetSession& session,
    const RegionalCoolingFrame& frame, double ageSeconds) {
    const auto& grid = postImpactPlanetGrid();
    auto& shells = session.readingShells;
    PostImpactPlanetCooling result{};
    std::array<std::vector<thermoelasticStrip::ThermalStrainSample>, postImpactPlanetRegionCount> lidStrainProfiles;
    result.origin = session.origin;
    result.radiatedEnergyJoules = frame.radiatedEnergyJoules;
    result.transferredHeatFromWarmRegionsJoules = frame.transferredHeatFromWarmRegionsJoules;
    for (std::size_t region = 0; region < frame.columns.size(); ++region) {
        const double area = grid.cellAreasSquareMeters[region];
        const auto& column = frame.columns[region];
        result.surfaceTemperaturesKelvin[region] = column.surfaceTemperatureKelvin;
        result.absorbedEnergyJoules += session.insolation[region] * area * ageSeconds;
        for (std::size_t depth = 0; depth < column.shells.size(); ++depth) {
            shells[depth].equilibrium = column.shells[depth].equilibrium;
            result.storedEnergyLossJoules -= column.shells[depth].enthalpyChangeJoulesPerSquareMeter * area;
        }
        const double solidDepth = measurePostImpactSolidDepthMeters(shells, column.surfaceTemperatureKelvin);
        const auto volumeChange = measurePostImpactLidVolumeChange(shells, column.surfaceTemperatureKelvin, solidDepth);
        lidStrainProfiles[region] = buildPostImpactLidStrainProfile(shells, column.surfaceTemperatureKelvin, solidDepth);
        const double changeSinceStart = volumeChange.totalCubicMetersPerSquareMeter -
            session.initialLidVolumeChangeCubicMetersPerSquareMeter[region];
        result.surfaceContraction[region] = {solidDepth, changeSinceStart};
        result.solidLidVolumeChangeCubicMeters += changeSinceStart * area;
    }
    for (std::size_t edgeIndex = 0; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        result.lidBoundaryLoads[edgeIndex] = measurePostImpactLidBoundaryLoad(
            lidStrainProfiles[edge.firstCellIndex], lidStrainProfiles[edge.secondCellIndex]);
    }
    return result;
}

} // namespace

std::optional<PostImpactPlanetSession> buildPostImpactPlanetSession(bool includeSunlight, std::optional<std::uint64_t> impactSeed) {
    const auto& grid = postImpactPlanetGrid();
    if (grid.cellDirections.size() != postImpactPlanetRegionCount || grid.edges.size() != postImpactPlanetEdgeCount) {
        return std::nullopt;
    }
    auto setup = buildPostImpactCoolingSetup(coolingSamplesPerDoubling);
    if (!setup) return std::nullopt;
    initializeMantleAdiabat(setup->shells);
    auto initial = buildPostImpactPlanetInitialState(*setup, grid, impactSeed);
    if (!initial) return std::nullopt;
    auto adjacency = buildPlanetHeatAdjacency(grid, *setup);
    PostImpactPlanetSession session{std::move(*setup), std::move(adjacency),
        includeSunlight ? computePostImpactInsolation(grid) : std::array<double, postImpactPlanetRegionCount>{},
        std::move(initial->initialEnthalpy), {}, std::move(initial->frame), {}, {}, {},
        initial->initialLidVolumeChangeCubicMetersPerSquareMeter, initial->origin};
    session.cursor.nextStepLimitSeconds = session.setup.firstStepSeconds;
    session.readingShells = session.setup.shells;
    session.trial = session.confirmed;
    return session;
}

std::optional<PostImpactPlanetCooling> samplePostImpactPlanetCooling(PostImpactPlanetSession& session,
    double elapsedSeconds, ParallelExecutor executor, std::stop_token stop) {
    if (!std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0 || executor.slotCount == 0U) return std::nullopt;
    session.scratch.resize(executor.slotCount);
    for (auto& slot : session.scratch) slot.resize(session.setup.shells.size());
    return sampleCoolingSchedule(session.cursor, session.confirmed, session.trial, elapsedSeconds,
        session.setup.firstStepSeconds, session.setup.stepGrowth,
        [&](const auto& current, auto& trial, double step, double, double, bool) { return advancePlanetTrial(session, current, trial, step, executor, stop); },
        [&](const auto& frame, double age) { return measurePlanetCooling(session, frame, age); }, stop);
}

std::optional<PostImpactPlanetCooling> evaluatePostImpactPlanetCooling(double elapsedSeconds, bool includeSunlight,
    std::optional<std::uint64_t> impactSeed, ParallelExecutor executor, std::stop_token stop) {
    if (!std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0 || stop.stop_requested()) return std::nullopt;
    auto session = buildPostImpactPlanetSession(includeSunlight, impactSeed);
    return session ? samplePostImpactPlanetCooling(*session, elapsedSeconds, executor, stop) : std::nullopt;
}

} // namespace derivean::simulation::postImpact
