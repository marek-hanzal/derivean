#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "post-impact-covered-melt/fn/CapturePostImpactCoveredMeltLayer.hpp"
#include "post-impact-lid-deformation/fn/AdvancePostImpactLidDeformation.hpp"
#include "post-impact-lid-deformation/fn/SelectPostImpactLidDeformation.hpp"
#include "post-impact-lid-load/fn/MeasurePostImpactLidBoundaryLoad.hpp"
#include "post-impact-lid-strain/fn/BuildPostImpactLidStrainProfile.hpp"
#include "post-impact-lid-transport/fn/ReadPostImpactLidTransport.hpp"
#include "post-impact-melt-connection/fn/MeasurePostImpactMeltConnection.hpp"
#include "post-impact-melt-connection/fn/PostImpactMeltEdgeIndex.hpp"
#include "post-impact-melt-cooling/fn/CouplePostImpactMeltCooling.hpp"
#include "post-impact-melt-pressure/fn/MeasurePostImpactMeltPressure.hpp"

#include "cooling-schedule/fn/SampleCoolingSchedule.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "post-impact-convection/fn/PreparePostImpactConvection.hpp"
#include "post-impact-convective-step/fn/AdvancePostImpactColumnCooling.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"
#include "post-impact-cooling/fn/BuildPostImpactCoolingSetup.hpp"
#include "post-impact-cooling/fn/MeasurePostImpactSolidDepth.hpp"
#include "post-impact-planet-heat/fn/ExchangePostImpactPlanetHeat.hpp"
#include "post-impact-planet-initial-state/fn/BuildPostImpactPlanetInitialState.hpp"
#include "post-impact-planet-insolation/fn/ComputePostImpactInsolation.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "post-impact-relief/fn/MeasurePostImpactLidVolumeChange.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::simulation::postImpact {

namespace {

[[nodiscard]] PostImpactSurfaceContraction measureRegionalContraction(PostImpactPlanetSession& session,
                                                                      const RegionalCoolingFrame& frame,
                                                                      std::size_t region) {
    auto& shells = session.readingShells;
    const auto& column = frame.columns[region];
    for (std::size_t depth = 0; depth < shells.size(); ++depth) {
        shells[depth].equilibrium = column.shells[depth].equilibrium;
    }
    const double solidDepth = measurePostImpactSolidDepthMeters(shells, column.surfaceTemperatureKelvin);
    const auto volumeChange = measurePostImpactLidVolumeChange(shells, column.surfaceTemperatureKelvin, solidDepth);
    return {solidDepth, volumeChange.totalCubicMetersPerSquareMeter -
                            session.initialLidVolumeChangeCubicMetersPerSquareMeter[region]};
}

void advanceRegionalLid(PostImpactPlanetSession& session, RegionalCoolingFrame& frame,
                        std::optional<double> fractureAgeSeconds) {
    if (!frame.lidDeformation) {
        return;
    }
    auto& lid = *frame.lidDeformation;
    const auto& grid = postImpactPlanetGrid();
    std::array<PostImpactSurfaceContraction, shearFracture::maximumCoupledShearContacts> outerBanks{};
    for (std::size_t index = 0; index < lid.contactCount; ++index) {
        const auto& edge = grid.edges[lid.edgeIndices[index]];
        outerBanks[index] = measureRegionalContraction(
            session, frame, edge.firstCellIndex == lid.sharedRegionIndex ? edge.secondCellIndex : edge.firstCellIndex);
    }
    lid = advancePostImpactLidDeformation(lid, measureRegionalContraction(session, frame, lid.sharedRegionIndex),
                                          outerBanks, fractureAgeSeconds, session.holdPrimaryLidContact);
}

[[nodiscard]] bool advancePlanetTrial(PostImpactPlanetSession& session, const RegionalCoolingFrame& current,
                                      RegionalCoolingFrame& trial, double stepSeconds, double startAgeSeconds,
                                      double convectionDecisionStepSeconds, bool sampling, ParallelExecutor executor,
                                      std::stop_token stop) {
    const auto& grid = postImpactPlanetGrid();
    std::array<std::optional<double>, postImpactPlanetRegionCount> transferredHeat{};
    std::array<bool, postImpactPlanetRegionCount> usedSplit{};
    const bool allowSplit = current.allowSplitConvection ||
                            maySplitPostImpactConvection(session.setup, startAgeSeconds, convectionDecisionStepSeconds);
    auto advanceRegion = [&](std::size_t region, std::size_t workerSlot) noexcept {
        if (stop.stop_requested()) {
            return;
        }
        auto& column = trial.columns[region];
        const auto geometry = readRegionalCoolingShells(session, region);
        const auto heat =
            gatherPostImpactPlanetHeat(grid, session.adjacency, session.setup.enthalpyTable, geometry, current, column,
                                       session.initialEnthalpy[region], region, stepSeconds);
        if (!heat) {
            return;
        }
        preparePostImpactConvection(geometry, column.shells, column.surfaceTemperatureKelvin);
        const auto temperature = advancePostImpactColumnCooling(
            session.setup, geometry, column.shells, session.scratch[workerSlot], session.initialEnthalpy[region],
            stepSeconds, session.insolation[region], allowSplit, usedSplit[region]);
        if (!temperature) {
            return;
        }
        column.surfaceTemperatureKelvin = *temperature;
        transferredHeat[region] = heat;
    };
    // Size reusable trial storage before workers take ownership of their disjoint columns.
    for (auto& column : trial.columns) {
        column.shells.resize(session.setup.shells.size());
    }
    if (executor.dispatch) {
        executor.dispatch(
            executor.context, trial.columns.size(),
            [](void* context, std::size_t item, std::size_t slot) noexcept {
                (*static_cast<decltype(advanceRegion)*>(context))(item, slot);
            },
            &advanceRegion);
    } else {
        for (std::size_t region = 0; region < trial.columns.size(); ++region) {
            advanceRegion(region, 0U);
        }
    }
    trial.radiatedEnergyJoules = current.radiatedEnergyJoules;
    trial.transferredHeatFromWarmRegionsJoules = current.transferredHeatFromWarmRegionsJoules;
    for (std::size_t region = 0; region < trial.columns.size(); ++region) {
        if (!transferredHeat[region]) {
            return false;
        }
        const double radiation = material::computeRadiativeHeatFluxWattsPerSquareMeter(
            bareSurfaceEmissivity, trial.columns[region].surfaceTemperatureKelvin, 0.0);
        trial.radiatedEnergyJoules += radiation * grid.cellAreasSquareMeters[region] * stepSeconds;
        trial.transferredHeatFromWarmRegionsJoules += *transferredHeat[region];
    }
    trial.lidDeformation = current.lidDeformation;
    trial.allowSplitConvection = current.allowSplitConvection || std::ranges::any_of(usedSplit, [](bool used) {
                                     return used;
                                 });
    advanceRegionalLid(session, trial, sampling ? std::nullopt : std::optional{startAgeSeconds + stepSeconds});
    return true;
}

[[nodiscard]] PostImpactPlanetCooling measurePlanetCooling(PostImpactPlanetSession& session,
                                                           const RegionalCoolingFrame& frame, double ageSeconds) {
    const auto& grid = postImpactPlanetGrid();
    auto& shells = session.readingShells;
    PostImpactPlanetCooling result{};
    std::array<std::vector<thermoelasticStrip::ThermalStrainSample>, postImpactPlanetRegionCount> lidStrainProfiles;
    result.origin = session.origin;
    result.lidDeformation = frame.lidDeformation;
    if (frame.lidDeformation) {
        result.lidTransport = readPostImpactLidTransport(*frame.lidDeformation);
    }
    result.radiatedEnergyJoules = frame.radiatedEnergyJoules;
    result.transferredHeatFromWarmRegionsJoules = frame.transferredHeatFromWarmRegionsJoules;
    for (std::size_t region = 0; region < frame.columns.size(); ++region) {
        const double area = grid.cellAreasSquareMeters[region];
        const auto& column = frame.columns[region];
        result.surfaceTemperaturesKelvin[region] = column.surfaceTemperatureKelvin;
        result.absorbedEnergyJoules += session.insolation[region] * area * ageSeconds;
        const auto contraction = measureRegionalContraction(session, frame, region);
        result.surfaceContraction[region] = contraction;
        result.solidLidVolumeChangeCubicMeters += contraction.volumeChangeCubicMetersPerSquareMeter * area;
        lidStrainProfiles[region] =
            buildPostImpactLidStrainProfile(shells, column.surfaceTemperatureKelvin, contraction.solidDepthMeters);
        for (const auto& shell : column.shells) {
            result.storedEnergyLossJoules -= shell.enthalpyChangeJoulesPerSquareMeter * area;
        }
    }
    for (std::size_t edgeIndex = 0; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        result.lidBoundaryLoads[edgeIndex] = measurePostImpactLidBoundaryLoad(lidStrainProfiles[edge.firstCellIndex],
                                                                              lidStrainProfiles[edge.secondCellIndex]);
    }
    const auto meltEdgeIndex = postImpactMeltEdgeIndex(grid);
    const auto& meltEdge = grid.edges[meltEdgeIndex];
    const auto firstRegion = meltEdge.firstCellIndex;
    const auto secondRegion = meltEdge.secondCellIndex;
    const std::array regionalGeometry{readRegionalCoolingShells(session, firstRegion),
                                      readRegionalCoolingShells(session, secondRegion)};
    result.meltConnection = measurePostImpactMeltConnection(
        session.setup.shells, {frame.columns[firstRegion].shells, frame.columns[secondRegion].shells},
        {session.initialEnthalpy[firstRegion], session.initialEnthalpy[secondRegion]},
        {result.surfaceContraction[firstRegion].solidDepthMeters,
         result.surfaceContraction[secondRegion].solidDepthMeters},
        meltEdgeIndex, meltEdge, grid.planetRadiusMeters, regionalGeometry);
    if (auto& connection = *result.meltConnection; connection.passage) {
        connection.pressure =
            measurePostImpactMeltPressure(regionalGeometry, *connection.passage, meltEdge.edgeLengthMeters);
        if (!session.meltCoolingEvent) {
            result.coveredMeltLayer = capturePostImpactCoveredMeltLayer(session, frame, connection, grid);
        }
    }
    if (session.meltCoolingEvent) {
        result.meltCooling = readPostImpactMeltCooling(session, frame);
    }
    return result;
}

} // namespace

std::optional<PostImpactPlanetSession> buildPostImpactPlanetSession(bool includeSunlight,
                                                                    std::optional<std::uint64_t> impactSeed,
                                                                    PostImpactPhaseLaw phaseLaw) {
    const auto& grid = postImpactPlanetGrid();
    if (grid.cellDirections.size() != postImpactPlanetRegionCount || grid.edges.size() != postImpactPlanetEdgeCount) {
        return std::nullopt;
    }
    auto setup = buildPostImpactCoolingSetup(coolingSamplesPerDoubling, phaseLaw);
    if (!setup) {
        return std::nullopt;
    }
    initializeMantleAdiabat(setup->shells);
    auto initial = buildPostImpactPlanetInitialState(*setup, grid, impactSeed);
    if (!initial) {
        return std::nullopt;
    }
    const auto insolation =
        includeSunlight ? computePostImpactInsolation(grid) : std::array<double, postImpactPlanetRegionCount>{};
    if (impactSeed) {
        std::array<double, postImpactPlanetRegionCount> initialTemperature;
        std::ranges::transform(initial->frame.columns, initialTemperature.begin(),
                               &RegionalCoolingColumn::surfaceTemperatureKelvin);
        initial->frame.lidDeformation = selectPostImpactLidDeformation(insolation, initialTemperature);
    }
    auto adjacency = buildPlanetHeatAdjacency(grid, *setup);
    PostImpactPlanetSession session{std::move(*setup),
                                    std::move(adjacency),
                                    insolation,
                                    std::move(initial->initialEnthalpy),
                                    {},
                                    std::move(initial->frame),
                                    {},
                                    {},
                                    {},
                                    initial->initialLidVolumeChangeCubicMetersPerSquareMeter,
                                    initial->origin};
    session.cursor.nextStepLimitSeconds = session.setup.firstStepSeconds;
    session.readingShells = session.setup.shells;
    advanceRegionalLid(session, session.confirmed, std::nullopt);
    session.trial = session.confirmed;
    return session;
}

std::optional<PostImpactPlanetCooling> samplePostImpactPlanetCooling(PostImpactPlanetSession& session,
                                                                     double elapsedSeconds, ParallelExecutor executor,
                                                                     std::stop_token stop) {
    if (!std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0 || executor.slotCount == 0U) {
        return std::nullopt;
    }
    if (session.meltCoolingPlan) {
        const double startAge = time::toTotalSeconds(session.meltCoolingPlan->startClock);
        if (!std::isfinite(startAge) || startAge < 0.0) {
            return std::nullopt;
        }
    }
    session.scratch.resize(executor.slotCount);
    for (auto& slot : session.scratch) {
        slot.resize(session.setup.shells.size());
    }
    const auto advance = [&](const auto& current, auto& trial, double step, double age, double lookahead,
                             bool sampling) {
        return advancePlanetTrial(session, current, trial, step, age, sampling ? lookahead : step, sampling, executor,
                                  stop);
    };
    while (const auto checkpoint = nextPostImpactMeltCoolingCheckpoint(session)) {
        if (*checkpoint > elapsedSeconds) {
            break;
        }
        if (!session.meltCoolingEvent) {
            // Repeat the displayed sample exactly before making it the first event checkpoint.
            auto captured = sampleCoolingSchedule(
                session.cursor, session.confirmed, session.trial, *checkpoint, session.setup.firstStepSeconds,
                session.setup.stepGrowth, advance,
                [](const auto& frame, double) {
                    return frame;
                },
                stop);
            if (!captured || stop.stop_requested()) {
                return std::nullopt;
            }
            const auto initialLayer = measurePlanetCooling(session, *captured, *checkpoint).coveredMeltLayer;
            if (!couplePostImpactMeltCooling(session, *captured, initialLayer)) {
                return std::nullopt;
            }
            session.confirmed = std::move(*captured);
            session.cursor.ageSeconds = *checkpoint;
            continue;
        }
        if (!sampleCoolingSchedule(
                session.cursor, session.confirmed, session.trial, *checkpoint, session.setup.firstStepSeconds,
                session.setup.stepGrowth, advance,
                [](const auto&, double) {
                    return true;
                },
                stop, true)) {
            return std::nullopt;
        }
        if (!couplePostImpactMeltCooling(session, session.confirmed, std::nullopt)) {
            return std::nullopt;
        }
    }
    return sampleCoolingSchedule(
        session.cursor, session.confirmed, session.trial, elapsedSeconds, session.setup.firstStepSeconds,
        session.setup.stepGrowth, advance,
        [&](const auto& frame, double age) {
            return measurePlanetCooling(session, frame, age);
        },
        stop);
}

std::optional<PostImpactPlanetCooling> evaluatePostImpactPlanetCooling(double elapsedSeconds, bool includeSunlight,
                                                                       std::optional<std::uint64_t> impactSeed,
                                                                       ParallelExecutor executor,
                                                                       std::stop_token stop) {
    if (!std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0 || stop.stop_requested()) {
        return std::nullopt;
    }
    auto session = buildPostImpactPlanetSession(includeSunlight, impactSeed);
    return session ? samplePostImpactPlanetCooling(*session, elapsedSeconds, executor, stop) : std::nullopt;
}

} // namespace derivean::simulation::postImpact
