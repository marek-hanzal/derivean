// Cohesive Day-Night time-scale engine test suite (461 lines): verifies default 30x preset, decoupled 1:1 player
// physics schedule, solar rotation rates across Pause/1x/30x/120x/600x, accelerated ocean tidal forcing, and bitwise
// deterministic replay.
#include "surface-session/SurfaceSessionLifecycleTests.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "live-surface-time/constant/DayNightTimeScaleConstants.hpp"
#include "live-surface-time/fn/DayNightTimeScaleOperations.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-session/fn/EvaluatePlanetSkyObservation.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <initializer_list>
#include <numbers>
#include <utility>

namespace derivean::engine::test::detail {
namespace {

using namespace derivean::engine::liveSurfaceTime;
using namespace derivean::engine::planetRun;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceFlowPatch;
using namespace derivean::engine::surfaceSession;

[[nodiscard]] std::shared_ptr<const Snapshot> buildWetOceanPlanetSnapshot(std::uint64_t runIdentity,
                                                                          std::uint64_t revision,
                                                                          simulation::time::SampleTime sampleTime) {
    Configuration configuration{};
    configuration.seed = 91U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 100U;
    configuration.targetStep = 0U;
    auto initialized = simulation::planetEvolution::initializePlanetColumns(toPlanetParameters(configuration));
    if (!initialized) {
        return nullptr;
    }
    initialized->revision = revision;
    const double cellAreaSquareMeters = (4.0 * std::numbers::pi * 6.371e6 * 6.371e6) /
                                        static_cast<double>(std::max<std::size_t>(1U, initialized->columnCount()));
    std::fill(initialized->waterMassKilograms.begin(), initialized->waterMassKilograms.end(),
              1025.0 * 20.0 * cellAreaSquareMeters);
    std::fill(initialized->surfaceIceMassKilograms.begin(), initialized->surfaceIceMassKilograms.end(), 0.0);
    std::fill(initialized->surfaceIceFraction.begin(), initialized->surfaceIceFraction.end(), 0.0);
    std::fill(initialized->surfaceLiquidFraction.begin(), initialized->surfaceLiquidFraction.end(), 0.0);
    std::fill(initialized->surfaceTemperatureKelvin.begin(), initialized->surfaceTemperatureKelvin.end(), 290.0);
    std::fill(initialized->crustTemperatureKelvin.begin(), initialized->crustTemperatureKelvin.end(), 290.0);
    const auto balance = simulation::planetColumns::computePlanetColumnBalance(*initialized, nullptr);
    const auto reference = simulation::planetColumns::computeSurfaceReference(*initialized, nullptr);
    auto columns = std::make_shared<const simulation::planetColumns::PlanetColumns>(std::move(*initialized));
    auto sample = std::make_shared<const PlanetSample>(PlanetSample{std::move(columns), sampleTime});
    return std::make_shared<const Snapshot>(Snapshot{runIdentity, std::move(sample), balance, reference, 1U, {}, 91U});
}

[[nodiscard]] bool areDoublesBitwiseEqual(double first, double second) noexcept {
    std::uint64_t firstBits = 0U;
    std::uint64_t secondBits = 0U;
    std::memcpy(&firstBits, &first, sizeof(firstBits));
    std::memcpy(&secondBits, &second, sizeof(secondBits));
    return firstBits == secondBits;
}

[[nodiscard]] bool verifyDayNightPresetCatalogAndScheduleMath() {
    if (defaultDayNightTimeScalePreset != DayNightTimeScalePreset::DefaultAccelerated ||
        dayNightTimeScaleMultiplier(defaultDayNightTimeScalePreset) != 30U ||
        dayNightTimeScaleIdentifier(defaultDayNightTimeScalePreset) != "30x") {
        std::fprintf(stderr, "[FAIL] DayNightTimeScale: expected 30x default preset (48 real minutes per 24h day)\n");
        return false;
    }

    constexpr std::array<std::pair<DayNightTimeScalePreset, std::uint32_t>, 5U> expectedMultipliers{{
        {DayNightTimeScalePreset::Paused, 0U},
        {DayNightTimeScalePreset::RealTime, 1U},
        {DayNightTimeScalePreset::DefaultAccelerated, 30U},
        {DayNightTimeScalePreset::Fast, 120U},
        {DayNightTimeScalePreset::TimeLapse, 600U},
    }};
    for (const auto& [preset, expectedMultiplier] : expectedMultipliers) {
        if (dayNightTimeScaleMultiplier(preset) != expectedMultiplier ||
            findDayNightTimeScalePresetByMultiplier(expectedMultiplier) != preset ||
            parseDayNightTimeScalePreset(dayNightTimeScaleIdentifier(preset)) != preset) {
            std::fprintf(stderr, "[FAIL] DayNightTimeScale: preset catalog round-trip mismatch for multiplier=%u\n",
                         expectedMultiplier);
            return false;
        }
        const auto schedule = computeLiveSurfaceWallClockStepSchedule(0.05, preset);
        const bool expectedPlaying = expectedMultiplier > 0U;
        if (schedule.playerPhysicsDeltaSeconds != 0.05 || schedule.activeMultiplier != expectedMultiplier ||
            schedule.advancesWorldTime != expectedPlaying ||
            schedule.localSurfacePhysicsDeltaSeconds != (expectedPlaying ? 0.05 : 0.0) ||
            std::abs(schedule.astronomicalDeltaSeconds - 0.05 * static_cast<double>(expectedMultiplier)) > 1.0e-12) {
            std::fprintf(stderr, "[FAIL] DayNightTimeScale: decoupled step schedule mismatch for multiplier=%u\n",
                         expectedMultiplier);
            return false;
        }
    }

    if (parseDayNightTimeScalePreset("0x") != DayNightTimeScalePreset::Paused ||
        parseDayNightTimeScalePreset("invalid").has_value() ||
        findDayNightTimeScalePresetByMultiplier(42U).has_value() ||
        stepDayNightTimeScalePreset(DayNightTimeScalePreset::Paused, -1) != DayNightTimeScalePreset::Paused ||
        stepDayNightTimeScalePreset(DayNightTimeScalePreset::TimeLapse, 1) != DayNightTimeScalePreset::TimeLapse ||
        stepDayNightTimeScalePreset(DayNightTimeScalePreset::DefaultAccelerated, 1) != DayNightTimeScalePreset::Fast ||
        stepDayNightTimeScalePreset(DayNightTimeScalePreset::Fast, -2) != DayNightTimeScalePreset::RealTime ||
        resolveResumedDayNightTimeScalePreset(DayNightTimeScalePreset::Paused) !=
            DayNightTimeScalePreset::DefaultAccelerated ||
        resolveResumedDayNightTimeScalePreset(DayNightTimeScalePreset::Fast) != DayNightTimeScalePreset::Fast) {
        std::fprintf(stderr, "[FAIL] DayNightTimeScale: stepping, parsing, or resume resolution check failed\n");
        return false;
    }

    const auto invalidZero = computeLiveSurfaceWallClockStepSchedule(0.0, DayNightTimeScalePreset::TimeLapse);
    const auto invalidNegative = computeLiveSurfaceWallClockStepSchedule(-0.05, DayNightTimeScalePreset::Fast);
    const auto invalidNotANumber = computeLiveSurfaceWallClockStepSchedule(std::numeric_limits<double>::quiet_NaN(),
                                                                           DayNightTimeScalePreset::Fast);
    if (invalidZero.advancesWorldTime || invalidZero.playerPhysicsDeltaSeconds != 0.0 ||
        invalidNegative.advancesWorldTime || invalidNotANumber.advancesWorldTime) {
        std::fprintf(stderr, "[FAIL] DayNightTimeScale: non-positive or NaN wall-clock duration was not rejected\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool verifySolarRotationRatesAndPlayerPhysicsDecoupling() {
    const std::int64_t epochSeconds = 4'568'000'000LL * simulation::chronology::secondsPerJulianYear;
    const simulation::time::SampleTime sampleTime{simulation::time::TimeMode::DayTime, 100U, 100U,
                                                  simulation::time::ExactSeconds{epochSeconds}};
    const auto initialSky = evaluatePlanetSkyAstronomy(sampleTime, true, 0.0, 42U);

    // 1. Paused (0x): 600 real seconds produces bitwise-identical Sun direction.
    const auto pausedSchedule = computeLiveSurfaceWallClockStepSchedule(600.0, DayNightTimeScalePreset::Paused);
    const auto pausedSky = evaluatePlanetSkyAstronomy(sampleTime, true, pausedSchedule.astronomicalDeltaSeconds, 42U);
    if (!areDoublesBitwiseEqual(initialSky.planet.sunDirectionUnit.coordinateX,
                                pausedSky.planet.sunDirectionUnit.coordinateX) ||
        !areDoublesBitwiseEqual(initialSky.planet.sunDirectionUnit.coordinateY,
                                pausedSky.planet.sunDirectionUnit.coordinateY) ||
        !areDoublesBitwiseEqual(initialSky.planet.sunDirectionUnit.coordinateZ,
                                pausedSky.planet.sunDirectionUnit.coordinateZ)) {
        std::fprintf(stderr, "[FAIL] DayNightTimeScale: Paused preset mutated Sun direction\n");
        return false;
    }

    const auto computeEquatorialHourAngleDegrees = [](const simulation::math::Vector3Double& startDirection,
                                                      const simulation::math::Vector3Double& endDirection) noexcept {
        const double startEquatorialLength = std::hypot(startDirection.coordinateX, startDirection.coordinateZ);
        const double endEquatorialLength = std::hypot(endDirection.coordinateX, endDirection.coordinateZ);
        if (!(startEquatorialLength > 1.0e-9) || !(endEquatorialLength > 1.0e-9)) {
            return 0.0;
        }
        const double cosineAngle = std::clamp((startDirection.coordinateX * endDirection.coordinateX +
                                               startDirection.coordinateZ * endDirection.coordinateZ) /
                                                  (startEquatorialLength * endEquatorialLength),
                                              -1.0, 1.0);
        return std::acos(cosineAngle) * (180.0 / std::numbers::pi);
    };
    const double solarDaySeconds = initialSky.planet.solarDaySeconds;

    // 2. Default 30x: 10 real minutes (600 s) = 18,000 s astronomical -> exact 360 * (18000 / solarDaySeconds) (~75
    // deg).
    const auto defaultSchedule =
        computeLiveSurfaceWallClockStepSchedule(600.0, DayNightTimeScalePreset::DefaultAccelerated);
    const auto defaultSky = evaluatePlanetSkyAstronomy(sampleTime, true, defaultSchedule.astronomicalDeltaSeconds, 42U);
    const double expectedDefaultHourAngleDegrees = 360.0 * (defaultSchedule.astronomicalDeltaSeconds / solarDaySeconds);
    const double defaultHourAngleDegrees =
        computeEquatorialHourAngleDegrees(initialSky.planet.sunDirectionUnit, defaultSky.planet.sunDirectionUnit);
    if (std::abs(defaultHourAngleDegrees - expectedDefaultHourAngleDegrees) > 0.5) {
        std::fprintf(stderr,
                     "[FAIL] DayNightTimeScale: 30x 10 min solar hour angle %.2f deg differed from expected %.2f deg\n",
                     defaultHourAngleDegrees, expectedDefaultHourAngleDegrees);
        return false;
    }

    // 3. Time-Lapse 600x: 60 real seconds = 36,000 s astronomical -> exact 360 * (36000 / solarDaySeconds) (~150 deg).
    const auto timeLapseSchedule = computeLiveSurfaceWallClockStepSchedule(60.0, DayNightTimeScalePreset::TimeLapse);
    const auto timeLapseSky =
        evaluatePlanetSkyAstronomy(sampleTime, true, timeLapseSchedule.astronomicalDeltaSeconds, 42U);
    const double expectedTimeLapseHourAngleDegrees =
        360.0 * (timeLapseSchedule.astronomicalDeltaSeconds / solarDaySeconds);
    const double timeLapseHourAngleDegrees =
        computeEquatorialHourAngleDegrees(initialSky.planet.sunDirectionUnit, timeLapseSky.planet.sunDirectionUnit);
    if (std::abs(timeLapseHourAngleDegrees - expectedTimeLapseHourAngleDegrees) > 0.5) {
        std::fprintf(stderr,
                     "[FAIL] DayNightTimeScale: 600x 60 s solar hour angle %.2f deg differed from expected %.2f deg\n",
                     timeLapseHourAngleDegrees, expectedTimeLapseHourAngleDegrees);
        return false;
    }

    // 4. Player physics decoupling: walking 20 x 0.05 s frames under Paused (0x) vs TimeLapse (600x) produces
    //    bitwise-identical explorer displacement and velocity.
    jolt::JoltLibrary joltGuard{};
    const auto drySnapshot = buildColdDryPlanetSnapshot(1U, 1U, sampleTime);
    if (!drySnapshot) {
        return false;
    }
    const auto relief = prepareSurfaceRelief(*drySnapshot, nullptr);
    if (!relief) {
        return false;
    }
    const double radiusMeters = drySnapshot->reference.meanSurfaceRadiusMeters;
    const glm::dvec3 siteDirection{0.0, 0.0, 1.0};
    SurfaceExplorer pausedExplorer = placeSurfaceExplorer(siteDirection);
    SurfaceExplorer timeLapseExplorer = placeSurfaceExplorer(siteDirection);
    settleSurfaceLanding(pausedExplorer, radiusMeters, *relief);
    settleSurfaceLanding(timeLapseExplorer, radiusMeters, *relief);
    SurfacePlayerCollision pausedCollision{};
    SurfacePlayerCollision timeLapseCollision{};
    SurfaceMotion forwardWalk{};
    forwardWalk.forward = 1.0;

    for (int frameIndex = 0; frameIndex < 20; ++frameIndex) {
        const auto pausedStep = computeLiveSurfaceWallClockStepSchedule(0.05, DayNightTimeScalePreset::Paused);
        const auto timeLapseStep = computeLiveSurfaceWallClockStepSchedule(0.05, DayNightTimeScalePreset::TimeLapse);
        advanceSurfaceExplorer(pausedCollision, pausedExplorer, forwardWalk, radiusMeters, 9.81,
                               maximumSurfaceAltitudeMeters, pausedStep.playerPhysicsDeltaSeconds, relief.get());
        advanceSurfaceExplorer(timeLapseCollision, timeLapseExplorer, forwardWalk, radiusMeters, 9.81,
                               maximumSurfaceAltitudeMeters, timeLapseStep.playerPhysicsDeltaSeconds, relief.get());
    }
    if (!areDoublesBitwiseEqual(pausedExplorer.chartMeters.x, timeLapseExplorer.chartMeters.x) ||
        !areDoublesBitwiseEqual(pausedExplorer.chartMeters.y, timeLapseExplorer.chartMeters.y) ||
        !areDoublesBitwiseEqual(pausedExplorer.altitudeMeters, timeLapseExplorer.altitudeMeters) ||
        !areDoublesBitwiseEqual(pausedExplorer.horizontalVelocityMetersPerSecond.x,
                                timeLapseExplorer.horizontalVelocityMetersPerSecond.x) ||
        !areDoublesBitwiseEqual(pausedExplorer.horizontalVelocityMetersPerSecond.y,
                                timeLapseExplorer.horizontalVelocityMetersPerSecond.y) ||
        !(glm::length(pausedExplorer.chartMeters) > 2.0)) {
        std::fprintf(stderr,
                     "[FAIL] DayNightTimeScale: player walking physics was not 1:1 bitwise decoupled from 600x\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool verifyAcceleratedTidalForcingAndBitwiseDeterministicReplay() {
    const std::int64_t epochSeconds = 4'568'000'000LL * simulation::chronology::secondsPerJulianYear;
    const simulation::time::SampleTime sampleTime{simulation::time::TimeMode::DayTime, 100U, 100U,
                                                  simulation::time::ExactSeconds{epochSeconds}};
    const auto oceanSnapshot = buildWetOceanPlanetSnapshot(7U, 1U, sampleTime);
    if (!oceanSnapshot) {
        std::fprintf(stderr, "[FAIL] DayNightTimeScale: failed building wet ocean snapshot\n");
        return false;
    }

    struct ReplayOutcome {
        double astronomicalElapsedSeconds = 0.0;
        double localPhysicsElapsedSeconds = 0.0;
        std::uint64_t completedSubsteps = 0U;
        simulation::time::SimulationClock lastTileClock{};
        simulation::astronomy::PlanetSkyAstronomyState finalSky{};
        double firstCellDepthMeters = 0.0;
        double firstCellTidalPotential = 0.0;
    };

    const auto runMixedReplay = [&]() -> std::optional<ReplayOutcome> {
        PersistentSurfaceFlowStore store{};
        const glm::dvec3 siteDirection{1.0, 0.0, 0.0};
        auto tile = selectOrAcquirePersistentSurfaceFlowTile(store, *oceanSnapshot, siteDirection, 0.0);
        if (!tile || !(*tile)->hasActiveMobileFlow) {
            return std::nullopt;
        }
        constexpr std::array<std::pair<DayNightTimeScalePreset, double>, 5U> sequence{{
            {DayNightTimeScalePreset::DefaultAccelerated, 0.05},
            {DayNightTimeScalePreset::Paused, 0.05},
            {DayNightTimeScalePreset::Fast, 0.05},
            {DayNightTimeScalePreset::TimeLapse, 0.05},
            {DayNightTimeScalePreset::RealTime, 0.05},
        }};
        double astronomicalElapsedSeconds = 0.0;
        double localPhysicsElapsedSeconds = 0.0;
        for (const auto& [preset, wallDeltaSeconds] : sequence) {
            const auto schedule = computeLiveSurfaceWallClockStepSchedule(wallDeltaSeconds, preset);
            if (!schedule.advancesWorldTime) {
                continue;
            }
            const auto startClock = simulation::time::advanceSimulationClock(
                oceanSnapshot->sample->time.elapsedSeconds.toSimulationClock(), astronomicalElapsedSeconds);
            const double clockScale = schedule.astronomicalDeltaSeconds / schedule.localSurfacePhysicsDeltaSeconds;
            auto stepped = stepActivePersistentSurfaceFlowTile(
                store, startClock, schedule.localSurfacePhysicsDeltaSeconds, nullptr, clockScale, true);
            if (!stepped) {
                return std::nullopt;
            }
            astronomicalElapsedSeconds += schedule.astronomicalDeltaSeconds;
            localPhysicsElapsedSeconds += schedule.localSurfacePhysicsDeltaSeconds;
        }
        const LocalSurfaceFlowPatch* activePatch = activePersistentSurfaceFlowTile(store);
        if (activePatch == nullptr || activePatch->state.cells.empty()) {
            return std::nullopt;
        }
        return ReplayOutcome{
            .astronomicalElapsedSeconds = astronomicalElapsedSeconds,
            .localPhysicsElapsedSeconds = localPhysicsElapsedSeconds,
            .completedSubsteps = activePatch->completedCanonicalSubsteps,
            .lastTileClock = activePatch->lastSimulationClock,
            .finalSky = evaluatePlanetSkyAstronomy(sampleTime, true, astronomicalElapsedSeconds, 91U),
            .firstCellDepthMeters = activePatch->state.cells.front().mobileDepthMeters,
            .firstCellTidalPotential = activePatch->state.cells.front().tidalPotentialJoulesPerKilogram,
        };
    };

    const auto firstRun = runMixedReplay();
    const auto secondRun = runMixedReplay();
    if (!firstRun || !secondRun) {
        std::fprintf(stderr, "[FAIL] DayNightTimeScale: wet ocean mixed-preset replay failed\n");
        return false;
    }

    // Expected: 0.05*(30 + 0 + 120 + 600 + 1) = 37.55 s astronomical, 4*0.05 = 0.20 s local SWE = 4 canonical substeps!
    const double expectedAstronomicalSeconds = 0.05 * (30.0 + 120.0 + 600.0 + 1.0);
    const double tileClockDeltaSeconds = simulation::time::computeSimulationClockDifferenceSeconds(
        firstRun->lastTileClock, sampleTime.elapsedSeconds.toSimulationClock());
    if (std::abs(firstRun->astronomicalElapsedSeconds - expectedAstronomicalSeconds) > 1.0e-12 ||
        std::abs(firstRun->localPhysicsElapsedSeconds - 0.20) > 1.0e-12 || firstRun->completedSubsteps != 4U ||
        std::abs(tileClockDeltaSeconds - expectedAstronomicalSeconds) > 1.0e-6) {
        std::fprintf(stderr,
                     "[FAIL] DayNightTimeScale: accelerated tidal/SWE substeps mismatch (astronomical=%.3f "
                     "physics=%.3f substeps=%llu tileClockDelta=%.3f)\n",
                     firstRun->astronomicalElapsedSeconds, firstRun->localPhysicsElapsedSeconds,
                     static_cast<unsigned long long>(firstRun->completedSubsteps), tileClockDeltaSeconds);
        return false;
    }

    const bool bitwiseMatch =
        areDoublesBitwiseEqual(firstRun->astronomicalElapsedSeconds, secondRun->astronomicalElapsedSeconds) &&
        areDoublesBitwiseEqual(firstRun->localPhysicsElapsedSeconds, secondRun->localPhysicsElapsedSeconds) &&
        firstRun->completedSubsteps == secondRun->completedSubsteps &&
        areDoublesBitwiseEqual(firstRun->finalSky.planet.sunDirectionUnit.coordinateX,
                               secondRun->finalSky.planet.sunDirectionUnit.coordinateX) &&
        areDoublesBitwiseEqual(firstRun->finalSky.planet.sunDirectionUnit.coordinateY,
                               secondRun->finalSky.planet.sunDirectionUnit.coordinateY) &&
        areDoublesBitwiseEqual(firstRun->finalSky.planet.sunDirectionUnit.coordinateZ,
                               secondRun->finalSky.planet.sunDirectionUnit.coordinateZ) &&
        areDoublesBitwiseEqual(firstRun->firstCellDepthMeters, secondRun->firstCellDepthMeters) &&
        areDoublesBitwiseEqual(firstRun->firstCellTidalPotential, secondRun->firstCellTidalPotential);
    if (!bitwiseMatch) {
        std::fprintf(stderr, "[FAIL] DayNightTimeScale: mixed-preset replay was not bitwise deterministic\n");
        return false;
    }

    // 60 Hz & variable frame-rate invariance at 600x, plus 600x -> 1x mid-substep switch:
    // - 3 x (0.05/3) s (60 Hz) matches 1 x 0.05 s (20 Hz) at exact T0 + 30.0 s (zero overshoot).
    // - Non-divisor frame sizes 0.03 + 0.03 + 0.04 s match 2 x 0.05 s at exact T0 + 60.0 s.
    const auto runCustomFrameSequence = [&](std::initializer_list<std::pair<DayNightTimeScalePreset, double>> frames,
                                            std::uint64_t expectedSubsteps) -> std::optional<double> {
        PersistentSurfaceFlowStore store{};
        const glm::dvec3 siteDirection{1.0, 0.0, 0.0};
        auto tile = selectOrAcquirePersistentSurfaceFlowTile(store, *oceanSnapshot, siteDirection, 0.0);
        if (!tile || !(*tile)->hasActiveMobileFlow) {
            return std::nullopt;
        }
        double astronomicalElapsedSeconds = 0.0;
        for (const auto& [preset, frameWallDeltaSeconds] : frames) {
            const auto schedule = computeLiveSurfaceWallClockStepSchedule(frameWallDeltaSeconds, preset);
            if (!schedule.advancesWorldTime) {
                continue;
            }
            const auto startClock = simulation::time::advanceSimulationClock(
                oceanSnapshot->sample->time.elapsedSeconds.toSimulationClock(), astronomicalElapsedSeconds);
            const double clockScale = schedule.astronomicalDeltaSeconds / schedule.localSurfacePhysicsDeltaSeconds;
            if (!stepActivePersistentSurfaceFlowTile(store, startClock, schedule.localSurfacePhysicsDeltaSeconds,
                                                     nullptr, clockScale, true)) {
                return std::nullopt;
            }
            astronomicalElapsedSeconds += schedule.astronomicalDeltaSeconds;
        }
        const LocalSurfaceFlowPatch* activePatch = activePersistentSurfaceFlowTile(store);
        if (activePatch == nullptr || activePatch->completedCanonicalSubsteps != expectedSubsteps) {
            return std::nullopt;
        }
        return simulation::time::computeSimulationClockDifferenceSeconds(activePatch->lastSimulationClock,
                                                                         sampleTime.elapsedSeconds.toSimulationClock());
    };
    const auto twentyHertzDeltaSeconds = runCustomFrameSequence({{DayNightTimeScalePreset::TimeLapse, 0.05}}, 1U);
    const auto sixtyHertzDeltaSeconds = runCustomFrameSequence({{DayNightTimeScalePreset::TimeLapse, 0.05 / 3.0},
                                                                {DayNightTimeScalePreset::TimeLapse, 0.05 / 3.0},
                                                                {DayNightTimeScalePreset::TimeLapse, 0.05 / 3.0}},
                                                               1U);
    const auto variableFrameRateDeltaSeconds = runCustomFrameSequence({{DayNightTimeScalePreset::TimeLapse, 0.03},
                                                                       {DayNightTimeScalePreset::TimeLapse, 0.03},
                                                                       {DayNightTimeScalePreset::TimeLapse, 0.04}},
                                                                      2U);
    const auto switchSixHundredToOneTimesDeltaSeconds =
        runCustomFrameSequence({{DayNightTimeScalePreset::TimeLapse, 0.05 / 3.0},
                                {DayNightTimeScalePreset::TimeLapse, 0.05 / 3.0},
                                {DayNightTimeScalePreset::RealTime, 0.05 / 3.0}},
                               1U);
    const double expectedSwitchDeltaSeconds = (0.05 / 3.0) * (600.0 + 600.0 + 1.0);
    if (!twentyHertzDeltaSeconds || !sixtyHertzDeltaSeconds || !variableFrameRateDeltaSeconds ||
        !switchSixHundredToOneTimesDeltaSeconds || std::abs(*twentyHertzDeltaSeconds - 30.0) > 1.0e-6 ||
        std::abs(*sixtyHertzDeltaSeconds - 30.0) > 1.0e-6 || std::abs(*variableFrameRateDeltaSeconds - 60.0) > 1.0e-6 ||
        std::abs(*switchSixHundredToOneTimesDeltaSeconds - expectedSwitchDeltaSeconds) > 1.0e-6) {
        std::fprintf(stderr,
                     "[FAIL] DayNightTimeScale: synchronized tidal clock diverged (20Hz=%.3f 60Hz=%.3f var=%.3f "
                     "600x->1x=%.4f expectedSwitch=%.4f)\n",
                     twentyHertzDeltaSeconds.value_or(-1.0), sixtyHertzDeltaSeconds.value_or(-1.0),
                     variableFrameRateDeltaSeconds.value_or(-1.0),
                     switchSixHundredToOneTimesDeltaSeconds.value_or(-1.0), expectedSwitchDeltaSeconds);
        return false;
    }

    // Switching to a freshly acquired distant ocean tile after 30x play and dropping to 1x must align tidal clock
    // directly to the live astronomical clock without retaining catch-up lag.
    {
        PersistentSurfaceFlowStore store{};
        auto initialTile =
            selectOrAcquirePersistentSurfaceFlowTile(store, *oceanSnapshot, glm::dvec3{1.0, 0.0, 0.0}, 0.0);
        if (!initialTile || !(*initialTile)->hasActiveMobileFlow) {
            return false;
        }
        const auto startClockZero = sampleTime.elapsedSeconds.toSimulationClock();
        if (!stepActivePersistentSurfaceFlowTile(store, startClockZero, 0.05, nullptr, 30.0, true)) {
            return false;
        }
        auto distantTile =
            selectOrAcquirePersistentSurfaceFlowTile(store, *oceanSnapshot, glm::dvec3{0.0, 0.0, 1.0}, 0.05);
        if (!distantTile || !(*distantTile)->hasActiveMobileFlow) {
            return false;
        }
        const auto liveClockAfterThirtyTimes = simulation::time::advanceSimulationClock(startClockZero, 1800.0);
        if (!stepActivePersistentSurfaceFlowTile(store, liveClockAfterThirtyTimes, 0.05, nullptr, 1.0, true)) {
            return false;
        }
        const LocalSurfaceFlowPatch* activePatch = activePersistentSurfaceFlowTile(store);
        const double synchronizedTileClockDeltaSeconds =
            activePatch != nullptr ? simulation::time::computeSimulationClockDifferenceSeconds(
                                         activePatch->lastSimulationClock, startClockZero)
                                   : -1.0;
        if (std::abs(synchronizedTileClockDeltaSeconds - 1800.05) > 1.0e-6) {
            std::fprintf(stderr,
                         "[FAIL] DayNightTimeScale: distant tile switch 30x->1x kept tidal lag (actual=%.3f s "
                         "expected=1800.050 s)\n",
                         synchronizedTileClockDeltaSeconds);
            return false;
        }
    }
    return true;
}

} // namespace

bool verifyDayNightTimeScaleDecouplingAndReplay() {
    return verifyDayNightPresetCatalogAndScheduleMath() && verifySolarRotationRatesAndPlayerPhysicsDecoupling() &&
           verifyAcceleratedTidalForcingAndBitwiseDeterministicReplay();
}

} // namespace derivean::engine::test::detail
