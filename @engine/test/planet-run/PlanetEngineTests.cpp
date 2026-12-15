#include "planet-run/PlanetEngineTests.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-diagnostics/fn/ReadPlanetInventory.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "planet-storage/service/PlanetStorage.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planetary-light/fn/Evaluate.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <numbers>
#include <thread>

namespace derivean::engine::test {
namespace {

[[nodiscard]] planetRun::Status waitUntilPausedOrFailed(const planetRun::PlanetRun& run) {
    for (int attempt = 0; attempt < 1000; ++attempt) {
        const auto status = run.read();
        if (status.phase == planetRun::Phase::paused || status.phase == planetRun::Phase::failed) {
            return status;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return run.read();
}

[[nodiscard]] bool checkFailure(bool condition, const char* message) {
    if (!condition) {
        std::fprintf(stderr, "FAIL engine: %s\n", message);
        return false;
    }
    return true;
}

[[nodiscard]] bool waitStorageOperation(planetStorage::PlanetStorage& storage, std::uint64_t operationNumber) {
    for (int attempt = 0; attempt < 1000; ++attempt) {
        storage.pump();
        const auto current = storage.read();
        if (current.operation && current.operation->number == operationNumber &&
            current.operation->phase != planetStorage::OperationPhase::pending) {
            return current.operation->phase == planetStorage::OperationPhase::succeeded;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return false;
}

[[nodiscard]] bool checkBidirectionalDayTimeAndArchive(planetRun::PlanetRun& run, const planetRun::Status& stepOne) {
    bool ok = true;
    ok &= checkFailure(!run.returnToDeepTime().has_value(), "PlanetRun::returnToDeepTime rejected in Deep Time");
    ok &= checkFailure(run.enterDayTime().has_value(), "PlanetRun::enterDayTime succeeds at intermediate step 1");
    const auto midDayStart = waitUntilPausedOrFailed(run);
    ok &= checkFailure(midDayStart.phase == planetRun::Phase::paused && midDayStart.snapshot &&
                           midDayStart.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime &&
                           midDayStart.snapshot->sample->time.step == 1U &&
                           midDayStart.snapshot->sample->time.elapsedSeconds ==
                               stepOne.snapshot->sample->time.elapsedSeconds,
                       "Intermediate enterDayTime preserves step 1 and exact elapsedSeconds");
    ok &= checkFailure(!run.enterDayTime().has_value(), "PlanetRun::enterDayTime rejected when already in Day Time");

    const simulation::time::ExactSeconds oneHour{3600};
    ok &= checkFailure(run.advanceDayTime(oneHour).has_value(), "PlanetRun::advanceDayTime(3600 s) succeeds at step 1");
    const auto midDayAdvanced = waitUntilPausedOrFailed(run);
    const auto expectedDayElapsed = stepOne.snapshot->sample->time.elapsedSeconds + oneHour;
    ok &= checkFailure(midDayAdvanced.phase == planetRun::Phase::paused && midDayAdvanced.snapshot &&
                           midDayAdvanced.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime &&
                           midDayAdvanced.snapshot->sample->time.step == 1U &&
                           midDayAdvanced.snapshot->sample->time.elapsedSeconds == expectedDayElapsed,
                       "Intermediate Day Time step advances by exact 3600 s");

    // Save/load intermediate Day Time state through PlanetStorage and resume Deep Time after reload.
    const auto archivePath = std::filesystem::temp_directory_path() / "derivean_intermediate_daytime_test.drvplanet";
    std::error_code removeError;
    std::filesystem::remove(archivePath, removeError);
    {
        planetStorage::PlanetStorage sourceStorage(run, planetStorage::planetCodec());
        const auto savedOperation = sourceStorage.savePlanet(archivePath);
        ok &= checkFailure(savedOperation.has_value() && waitStorageOperation(sourceStorage, *savedOperation),
                           "PlanetStorage saves intermediate Day Time archive");
    }
    {
        planetRun::PlanetRun reloadedRun;
        planetStorage::PlanetStorage targetStorage(reloadedRun, planetStorage::planetCodec());
        const auto loadedOperation = targetStorage.loadPlanet(archivePath);
        ok &= checkFailure(loadedOperation.has_value() && waitStorageOperation(targetStorage, *loadedOperation),
                           "PlanetStorage reloads intermediate Day Time archive");
        const auto reloadedStatus = reloadedRun.read();
        ok &= checkFailure(reloadedStatus.phase == planetRun::Phase::paused && reloadedStatus.snapshot &&
                               reloadedStatus.snapshot->sample->time == midDayAdvanced.snapshot->sample->time,
                           "Reloaded intermediate Day Time archive preserves exact clock and mode");
        ok &= checkFailure(reloadedRun.returnToDeepTime().has_value(),
                           "Reloaded Day Time planet returns cleanly to Deep Time");
        const auto reloadedDeep = waitUntilPausedOrFailed(reloadedRun);
        ok &= checkFailure(reloadedDeep.phase == planetRun::Phase::paused && reloadedDeep.snapshot &&
                               reloadedDeep.snapshot->sample->time.mode == simulation::time::TimeMode::DeepTime &&
                               reloadedDeep.snapshot->sample->time.step == 1U &&
                               reloadedDeep.snapshot->sample->time.elapsedSeconds == expectedDayElapsed,
                           "Reloaded planet returns to Deep Time at step 1 + 3600 s");
        ok &= checkFailure(reloadedRun.advance(1U).has_value(), "Reloaded planet advances Deep Time to step 2");
        const auto reloadedStepTwo = waitUntilPausedOrFailed(reloadedRun);
        const auto expectedStepTwo = simulation::time::deepTimeBoundary(2U, 4U).value();
        ok &= checkFailure(reloadedStepTwo.phase == planetRun::Phase::paused && reloadedStepTwo.snapshot &&
                               reloadedStepTwo.snapshot->sample->time == expectedStepTwo,
                           "Reloaded planet completes Deep Time step cleanly to exact step 2 boundary");
    }
    std::filesystem::remove(archivePath, removeError);

    // Return original run to Deep Time and advance cleanly to step 2.
    ok &= checkFailure(run.returnToDeepTime().has_value(), "Original PlanetRun::returnToDeepTime succeeds");
    const auto backDeep = waitUntilPausedOrFailed(run);
    ok &= checkFailure(backDeep.phase == planetRun::Phase::paused && backDeep.snapshot &&
                           backDeep.snapshot->sample->time.mode == simulation::time::TimeMode::DeepTime &&
                           backDeep.snapshot->sample->time.step == 1U &&
                           backDeep.snapshot->sample->time.elapsedSeconds == expectedDayElapsed,
                       "Original PlanetRun returns to Deep Time preserving exact elapsedSeconds");
    ok &= checkFailure(run.advance(1U).has_value(), "Original PlanetRun advances Deep Time after Day Time visit");
    const auto stepTwo = waitUntilPausedOrFailed(run);
    ok &= checkFailure(stepTwo.phase == planetRun::Phase::paused && stepTwo.snapshot &&
                           stepTwo.snapshot->sample->time == simulation::time::deepTimeBoundary(2U, 4U).value(),
                       "Original PlanetRun lands cleanly on exact step 2 boundary");
    return ok;
}

} // namespace

bool checkPlanetEngine() {
    bool ok = true;

    // 1. Test PlanetRun initialization, Deep Time advance, Day Time transition, picking & diagnostics.
    planetRun::PlanetRun run;
    planetRun::Configuration config{};
    config.seed = 42U;
    config.surfaceRefinements = 3U; // 642 columns
    config.stepCount = 4U;
    config.targetStep = 0U;
    config.mixingAmplitude = 0.05;

    ok &= checkFailure(run.start(config).has_value(), "PlanetRun::start succeeds");
    const auto initialStatus = waitUntilPausedOrFailed(run);
    ok &= checkFailure(initialStatus.phase == planetRun::Phase::paused && initialStatus.snapshot != nullptr,
                       "PlanetRun reaches paused step 0");
    if (!initialStatus.snapshot) {
        return false;
    }

    // Inspect initial magma-ocean surface before stepping.
    planetView::View view{};
    const auto initialOrbitalPick = planetView::pickScreen(*initialStatus.snapshot, view, 16.0 / 9.0, 0.5, 0.5);
    ok &= checkFailure(initialOrbitalPick.has_value(), "initial orbital center pick hits Voronoi planet surface");
    double initialSurfaceTemperatureKelvin = 0.0;
    if (initialOrbitalPick) {
        const auto initialSurfaceReading =
            planetView::inspectPosition(*initialStatus.snapshot, initialOrbitalPick->positionMeters);
        initialSurfaceTemperatureKelvin = initialSurfaceReading.temperatureKelvin;
        ok &= checkFailure(initialSurfaceReading.occupied && !initialSurfaceReading.isCentralCore &&
                               initialSurfaceReading.temperatureKelvin > 1000.0,
                           "initial step-0 surface starts at hot magma-ocean temperatures (>1000 K)");
    }

    // Advance 1 Deep Time step through compile-time PlanetGraph DAG (thermal evolution + gravity).
    ok &= checkFailure(run.advance(1U).has_value(), "PlanetRun::advance(1) succeeds");
    const auto stepOne = waitUntilPausedOrFailed(run);
    ok &= checkFailure(stepOne.phase == planetRun::Phase::paused && stepOne.snapshot &&
                           stepOne.snapshot->sample->time.step == 1U &&
                           stepOne.snapshot->sample->matter->fields->revision == 2U,
                       "PlanetRun advances to step 1 revision 2");

    // Verify diagnostics, real cooling energy loss, and exact mass/momentum conservation on committed interval.
    const auto inventory = planetDiagnostics::readPlanetInventory(*stepOne.snapshot);
    ok &= checkFailure(inventory.material.has_value() && inventory.thermodynamics.has_value() &&
                           inventory.gravitationalPotentialEnergyJoules.has_value(),
                       "PlanetDiagnostics succeeds on Voronoi snapshot");
    ok &= checkFailure(stepOne.snapshot->lastInterval.has_value() &&
                           stepOne.snapshot->lastInterval->endpointBalance.has_value(),
                       "Committed interval records endpoint balance");
    if (stepOne.snapshot->lastInterval && stepOne.snapshot->lastInterval->endpointBalance) {
        const auto& balance = *stepOne.snapshot->lastInterval->endpointBalance;
        const double totalPlanetaryMass = inventory.material ? inventory.material->massKilograms : 1.0;
        for (const auto& massDelta : balance.components) {
            ok &= checkFailure(std::abs(massDelta.kilograms) / totalPlanetaryMass < 1.0e-13,
                               "Coupled thermal + radial step conserves every species mass to < 1e-13");
        }
        // Over a Hadean Deep Time step, core differentiation, radiogenic decay, and surface quench
        // exchange >1e29 J of internal energy while rebuilding SurfaceReference and surfaceBvh.
        ok &= checkFailure(std::abs(balance.internalEnergyJoules) > 1.0e28,
                           "Deep Time step changes planetary internal energy materially");
        const auto& reference = stepOne.snapshot->sample->matter->reference;
        ok &= checkFailure(reference.maximumSurfaceRadiusMeters - reference.minimumSurfaceRadiusMeters > 1.0e3,
                           "Deep Time radial mechanics produces multi-kilometer isostatic relief");
    }

    // Verify Voronoi orbital + flat-map picking and depth inspection on the cooled solidified planet.
    const auto orbitalPick = planetView::pickScreen(*stepOne.snapshot, view, 16.0 / 9.0, 0.5, 0.5);
    ok &= checkFailure(orbitalPick.has_value(), "orbital center pick hits Voronoi planet surface");
    if (orbitalPick) {
        const auto surfaceReading = planetView::inspectPosition(*stepOne.snapshot, orbitalPick->positionMeters);
        ok &= checkFailure(surfaceReading.occupied && !surfaceReading.isCentralCore &&
                               surfaceReading.temperatureKelvin > 150.0 && surfaceReading.temperatureKelvin < 320.0 &&
                               surfaceReading.temperatureKelvin < initialSurfaceTemperatureKelvin - 800.0 &&
                               surfaceReading.liquidMassFraction < 1.0e-6 &&
                               surfaceReading.gravityMetersPerSecondSquared > 5.0,
                           "cooled surface inspection returns solidified radiative-equilibrium readings");
        const auto excessDepth = planetView::selectAtDepth(*stepOne.snapshot, *orbitalPick, 1.0e8);
        ok &= checkFailure(!excessDepth.has_value(), "excess depth beyond planet center is rejected");
        const auto coreSelection =
            planetView::selectAtDepth(*stepOne.snapshot, *orbitalPick, surfaceReading.surfaceRadiusMeters);
        ok &= checkFailure(coreSelection.has_value(), "exact center depth selection succeeds");
        if (coreSelection) {
            const auto coreReading = planetView::inspectPosition(*stepOne.snapshot, coreSelection->positionMeters);
            ok &=
                checkFailure(coreReading.occupied && coreReading.isCentralCore && coreReading.pressurePascals > 2.0e11,
                             "center inspection hits central core ball at >200 GPa");
        }
    }
    view.flatMap = true;
    ok &= checkFailure(view.daylight, "default PlanetView enables solar daylight");
    const auto mapPick = planetView::pickScreen(*stepOne.snapshot, view, 16.0 / 9.0, 0.5, 0.5);
    ok &= checkFailure(mapPick.has_value(), "2:1 flat map center pick succeeds");
    // Cover framing must map every edge/corner of 4:3, 16:9, and 21:9 viewports onto valid planet surface.
    for (const double aspect : {4.0 / 3.0, 16.0 / 9.0, 21.0 / 9.0}) {
        for (const double cornerX : {0.001, 0.999}) {
            for (const double cornerY : {0.001, 0.999}) {
                const auto cornerPick = planetView::pickScreen(*stepOne.snapshot, view, aspect, cornerX, cornerY);
                ok &= checkFailure(cornerPick.has_value(), "cover 2:1 flat map corner pick hits planet surface");
            }
        }
    }
    // Round-trip a zoomed & panned flat-map pick back to exact geographic coordinates.
    auto pannedMap = view;
    pannedMap.flatZoom = 2.0;
    pannedMap.flatCenterLongitudeRadians = 0.65;
    pannedMap.flatCenterLatitudeRadians = 0.35;
    pannedMap = planetView::clampFlatMapView(pannedMap, 16.0 / 9.0);
    const auto pannedCenterPick = planetView::pickScreen(*stepOne.snapshot, pannedMap, 16.0 / 9.0, 0.5, 0.5);
    ok &= checkFailure(pannedCenterPick.has_value(), "zoomed/panned flat map center pick succeeds");
    if (pannedCenterPick) {
        const auto reading = planetView::inspectPosition(*stepOne.snapshot, pannedCenterPick->positionMeters);
        const double expectedLongitudeDegrees = pannedMap.flatCenterLongitudeRadians * (180.0 / std::numbers::pi);
        const double expectedLatitudeDegrees = pannedMap.flatCenterLatitudeRadians * (180.0 / std::numbers::pi);
        ok &= checkFailure(std::abs(reading.longitudeDegrees - expectedLongitudeDegrees) < 0.05 &&
                               std::abs(reading.latitudeDegrees - expectedLatitudeDegrees) < 0.05,
                           "flat map center pick matches panned center longitude and latitude");
    }

    // 2. Test PlanetaryLight in Y-up frame.
    const auto light = planetaryLight::evaluateAt(stepOne.snapshot->sample->time.elapsedSeconds);
    ok &= checkFailure(light.has_value() && light->irradianceWattsPerSquareMeter > 800.0,
                       "PlanetaryLight evaluates valid solar irradiance");

    // 3. Test Archive v3 encoding/decoding, CRC-32 corruption rejection, legacy v2 rejection, and PlanetRestoration.
    const auto encoded = planetRestoration::encode(stepOne);
    ok &= checkFailure(encoded.has_value() && !encoded->empty(), "PlanetRestoration::encode produces archive v3 bytes");
    if (encoded) {
        auto corrupted = *encoded;
        corrupted[corrupted.size() / 2U] ^= std::byte{0xFF};
        ok &= checkFailure(!planetRestoration::decode(corrupted, 99U).has_value(),
                           "CRC-32 rejects corrupted archive bytes");

        auto legacyVersion = *encoded;
        legacyVersion[8] = std::byte{2}; // formatVersion 2
        ok &= checkFailure(!planetRestoration::decode(legacyVersion, 99U).has_value(),
                           "Archive v3 rejects legacy v2 tetrahedral format cleanly");

        const auto restored = planetRestoration::decode(*encoded, 99U);
        ok &= checkFailure(restored.has_value() && restored->snapshot != nullptr &&
                               restored->snapshot->sample->time == stepOne.snapshot->sample->time &&
                               restored->snapshot->sample->matter->fields->revision == 2U &&
                               restored->snapshot->sample->matter->fields->internalEnergyJoules ==
                                   stepOne.snapshot->sample->matter->fields->internalEnergyJoules,
                           "PlanetRestoration::decode round-trips cooled Voronoi snapshot bitwise");
    }

    // 4. Test bidirectional Deep Time <-> Day Time at intermediate step 1, archive roundtrip, and final step.
    ok &= checkBidirectionalDayTimeAndArchive(run, stepOne);
    ok &= checkFailure(run.runTo(4U).has_value(), "PlanetRun::runTo(4) succeeds");
    const auto deepEnd = waitUntilPausedOrFailed(run);
    ok &= checkFailure(deepEnd.phase == planetRun::Phase::paused && deepEnd.snapshot->sample->time.step == 4U,
                       "PlanetRun reaches final Deep Time step");
    ok &= checkFailure(run.enterDayTime().has_value(), "PlanetRun::enterDayTime succeeds");
    const auto dayStart = waitUntilPausedOrFailed(run);
    ok &= checkFailure(dayStart.snapshot && dayStart.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime,
                       "PlanetRun enters Day Time");
    ok &= checkFailure(run.advanceDayTime(simulation::time::ExactSeconds{1U, 2U}).has_value(),
                       "PlanetRun::advanceDayTime(1/2 s) succeeds");
    const auto dayNext = waitUntilPausedOrFailed(run);
    ok &= checkFailure(dayNext.phase == planetRun::Phase::paused &&
                           dayNext.snapshot->sample->time.elapsedSeconds ==
                               dayStart.snapshot->sample->time.elapsedSeconds + simulation::time::ExactSeconds{1U, 2U},
                       "Day Time advances by exact 1/2 s");
    ok &=
        checkFailure(run.returnToDeepTime().has_value(), "PlanetRun::returnToDeepTime succeeds past 4.568 Gyr horizon");
    const auto deepPastHorizon = waitUntilPausedOrFailed(run);
    ok &= checkFailure(deepPastHorizon.phase == planetRun::Phase::paused && deepPastHorizon.snapshot &&
                           deepPastHorizon.snapshot->sample->time.mode == simulation::time::TimeMode::DeepTime &&
                           deepPastHorizon.snapshot->sample->time.step == 4U &&
                           deepPastHorizon.snapshot->sample->time.elapsedSeconds ==
                               dayNext.snapshot->sample->time.elapsedSeconds,
                       "Returning to Deep Time past horizon preserves stepCount and exact elapsedSeconds");

    // 5. Record startup + step timings for 642, 2,562, and 10,242 columns!
    core::WorkQueue benchmarkQueue{4U};
    for (unsigned level : {3U, 4U, 5U}) {
        planetRun::Configuration benchConfig{};
        benchConfig.seed = 42U;
        benchConfig.surfaceRefinements = level;
        benchConfig.stepCount = 4568U;
        const auto t0 = std::chrono::steady_clock::now();
        auto init = planetRun::PlanetModel::initialize(benchConfig, 1U, {}, benchmarkQueue);
        const auto t1 = std::chrono::steady_clock::now();
        ok &= checkFailure(init.has_value(), "benchmark initialization succeeds");
        if (init) {
            const auto prepared = simulation::time::prepareDeepTimeSample((*init)->sample->time).value();
            const auto t2 = std::chrono::steady_clock::now();
            auto stepped = planetRun::PlanetModel::advance(**init, prepared, benchmarkQueue);
            const auto t3 = std::chrono::steady_clock::now();
            ok &= checkFailure(stepped.has_value(), "benchmark step succeeds");
            if (stepped && (*stepped)->lastInterval && (*stepped)->lastInterval->endpointBalance) {
                ok &= checkFailure(std::abs((*stepped)->lastInterval->endpointBalance->internalEnergyJoules) > 1.0e29,
                                   "1 Myr magma-ocean step exchanges >1e29 J coupled thermal and gravitational energy");
                const auto& reference = (*stepped)->sample->matter->reference;
                ok &= checkFailure(reference.maximumSurfaceRadiusMeters - reference.minimumSurfaceRadiusMeters > 1.0e3,
                                   "1 Myr step produces multi-kilometer isostatic relief");
            }
            if (level == 3U && stepped) {
                auto replayed = planetRun::PlanetModel::advance(**init, prepared, benchmarkQueue);
                ok &= checkFailure(replayed.has_value() &&
                                       (*replayed)->sample->matter->fields->internalEnergyJoules ==
                                           (*stepped)->sample->matter->fields->internalEnergyJoules &&
                                       (*replayed)->sample->matter->fields->surfaceRadiusMeters ==
                                           (*stepped)->sample->matter->fields->surfaceRadiusMeters &&
                                       (*replayed)->sample->matter->fields->components ==
                                           (*stepped)->sample->matter->fields->components,
                                   "PlanetModel::advance is bitwise deterministic on replay");
                core::WorkQueue singleThreadQueue{1U};
                auto singleThreaded = planetRun::PlanetModel::advance(**init, prepared, singleThreadQueue);
                ok &= checkFailure(singleThreaded.has_value() &&
                                       (*singleThreaded)->sample->matter->fields->internalEnergyJoules ==
                                           (*stepped)->sample->matter->fields->internalEnergyJoules &&
                                       (*singleThreaded)->sample->matter->fields->surfaceRadiusMeters ==
                                           (*stepped)->sample->matter->fields->surfaceRadiusMeters &&
                                       (*singleThreaded)->sample->matter->fields->components ==
                                           (*stepped)->sample->matter->fields->components,
                                   "PlanetModel::advance is 100% bitwise identical across 1 vs 4 threads");
            }
            double stepTwoMs = 0.0;
            if (stepped) {
                const auto preparedTwo = simulation::time::prepareDeepTimeSample((*stepped)->sample->time);
                if (preparedTwo) {
                    const auto t4 = std::chrono::steady_clock::now();
                    auto steppedTwo = planetRun::PlanetModel::advance(**stepped, *preparedTwo, benchmarkQueue);
                    const auto t5 = std::chrono::steady_clock::now();
                    ok &= checkFailure(steppedTwo.has_value(), "benchmark steady step 2 succeeds");
                    stepTwoMs = std::chrono::duration<double, std::milli>(t5 - t4).count();
                }
            }
            const double initMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
            const double stepMs = std::chrono::duration<double, std::milli>(t3 - t2).count();
            std::printf("  [Voronoi level %u | %u cols | %zu cells] init: %.2f ms | step1: %.2f ms | step2: %.2f ms\n",
                        level, (*init)->sample->matter->grid->totalCellCount,
                        world::cellCount(*(*init)->sample->matter->fields), initMs, stepMs, stepTwoMs);
        }
    }

    return ok;
}

} // namespace derivean::engine::test
