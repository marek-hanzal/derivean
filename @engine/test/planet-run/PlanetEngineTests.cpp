#include "planet-run/PlanetEngineTests.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-diagnostics/fn/ReadPlanetInventory.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "planet-storage/service/PlanetStorage.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planetary-light/fn/Evaluate.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <glm/geometric.hpp>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <map>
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

[[nodiscard]] double computeMeanSurfaceTemperature(const planetRun::Snapshot& snapshot) {
    const auto& fields = *snapshot.sample->matter->fields;
    const auto& grid = *fields.grid;
    double weightedSum = 0.0;
    double totalSolidAngle = 0.0;
    for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, fields.radialLayerCount);
        const double solidAngle = grid.cellSolidAnglesSteradians[column];
        weightedSum += solidAngle * snapshot.material[surfaceCell].temperatureKelvin;
        totalSolidAngle += solidAngle;
    }
    return totalSolidAngle > 0.0 ? (weightedSum / totalSolidAngle) : 0.0;
}

[[nodiscard]] double computeSurfaceMeltFraction(const planetRun::Snapshot& snapshot) {
    const auto& fields = *snapshot.sample->matter->fields;
    const auto& grid = *fields.grid;
    double totalMass = 0.0;
    double liquidMass = 0.0;
    for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, fields.radialLayerCount);
        for (const auto& component : snapshot.material[surfaceCell].components) {
            totalMass += component.solidMassKilograms + component.liquidMassKilograms;
            liquidMass += component.liquidMassKilograms;
        }
    }
    return totalMass > 0.0 ? (liquidMass / totalMass) : 0.0;
}

[[nodiscard]] double computeZoneIronFraction(const world::MaterialFields& fields, std::uint32_t firstLayer,
                                             std::uint32_t lastLayerInclusive, bool includeCentralCore) {
    double ironSum = 0.0;
    double totalSum = 0.0;
    if (includeCentralCore) {
        for (const auto& entry : world::componentsAt(fields, 0U)) {
            totalSum += entry.kilograms;
            if (entry.component == simulation::thermodynamics::ironComponent) {
                ironSum += entry.kilograms;
            }
        }
    }
    for (std::uint32_t layer = firstLayer; layer <= lastLayerInclusive && layer < fields.radialLayerCount; ++layer) {
        for (std::uint32_t column = 0U; column < fields.grid->totalCellCount; ++column) {
            const std::size_t cell = world::columnCellIndex(column, layer, fields.radialLayerCount);
            for (const auto& entry : world::componentsAt(fields, cell)) {
                totalSum += entry.kilograms;
                if (entry.component == simulation::thermodynamics::ironComponent) {
                    ironSum += entry.kilograms;
                }
            }
        }
    }
    return totalSum > 0.0 ? (ironSum / totalSum) : 0.0;
}

[[nodiscard]] bool checkStrangSplittingAndMagmaEvolution() {
    bool ok = true;
    core::WorkQueue workQueue{4U};
    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 3U; // 642 columns
    configuration.stepCount = 4568U;
    configuration.mixingAmplitude = 0.05;

    auto initialized = planetRun::PlanetModel::initialize(configuration, 100U, {}, workQueue);
    ok &= checkFailure(initialized.has_value(), "Strang convergence planet initializes");
    if (!initialized) {
        return false;
    }

    const double yearZeroSurfaceTemperature = computeMeanSurfaceTemperature(**initialized);
    const double yearZeroMeltFraction = computeSurfaceMeltFraction(**initialized);
    std::printf("  [Phase 4.1] 0 yr: T_surf=%.2f K melt=%.4f\n", yearZeroSurfaceTemperature, yearZeroMeltFraction);
    ok &= checkFailure(yearZeroSurfaceTemperature > 1850.0 && yearZeroMeltFraction > 0.75,
                       "Year-0 starts as globally molten magma ocean (T_surf > 1850 K, melt > 0.75)");

    // Check short timescales: 100 yr, 1 kyr, 10 kyr via Day Time intervals.
    const auto dayClock = simulation::time::enterDayTime((*initialized)->sample->time).value();
    planetRun::Snapshot dayBaseSnapshot = **initialized;
    dayBaseSnapshot.sample = std::make_shared<const planetRun::PlanetSampleStore::Sample>(
        planetRun::PlanetSampleStore::Sample{(*initialized)->sample->matter, dayClock, {}});
    for (const double years : {100.0, 1000.0, 10000.0}) {
        const simulation::time::ExactSeconds duration{
            static_cast<std::int64_t>(std::llround(years * simulation::chronology::secondsPerJulianYear))};
        const auto prepared = simulation::time::prepareDayTimeSample(dayClock, duration).value();
        auto evolved = planetRun::PlanetModel::advance(dayBaseSnapshot, prepared, workQueue);
        if (!evolved) {
            std::fprintf(stderr, "  short-timescale %.0f yr error: %s\n", years, evolved.error().c_str());
        }
        ok &= checkFailure(evolved.has_value(), "Short-timescale magma step succeeds");
        if (evolved) {
            const double surfaceTemperature = computeMeanSurfaceTemperature(**evolved);
            const double meltFraction = computeSurfaceMeltFraction(**evolved);
            std::printf("  [Phase 4.1] %6.0f yr: T_surf=%.2f K melt=%.4f\n", years, surfaceTemperature, meltFraction);
            if (years == 100.0) {
                ok &= checkFailure(meltFraction > 0.40, "100 yr step preserves active molten magma (melt > 0.40)");
            }
        }
    }

    // Compare 1 x 1 Myr vs 10 x 100 kyr via full coupled PlanetModel::advance (Strang splitting proof).
    const auto oneMegayearPrepared = simulation::time::prepareDeepTimeSample((*initialized)->sample->time).value();
    auto singleStep = planetRun::PlanetModel::advance(**initialized, oneMegayearPrepared, workQueue);
    ok &= checkFailure(singleStep.has_value(), "1 x 1 Myr Strang step succeeds");

    auto fineSnapshot = *initialized;
    planetRun::Configuration fineConfiguration = configuration;
    fineConfiguration.stepCount = configuration.stepCount * 10U; // 45,680 steps -> exact 100 kyr per step
    auto fineInitialized = planetRun::PlanetModel::initialize(fineConfiguration, 101U, {}, workQueue);
    ok &= checkFailure(fineInitialized.has_value(), "10 x 100 kyr planet initializes");
    if (fineInitialized) {
        fineSnapshot = *fineInitialized;
        for (int substepIndex = 0; substepIndex < 10; ++substepIndex) {
            const auto finePrepared = simulation::time::prepareDeepTimeSample(fineSnapshot->sample->time).value();
            auto nextSnapshot = planetRun::PlanetModel::advance(*fineSnapshot, finePrepared, workQueue);
            ok &= checkFailure(nextSnapshot.has_value(), "100 kyr substep succeeds");
            if (!nextSnapshot) {
                break;
            }
            fineSnapshot = *nextSnapshot;
        }
    }

    if (singleStep && fineSnapshot) {
        const double singleTemperature = computeMeanSurfaceTemperature(**singleStep);
        const double fineTemperature = computeMeanSurfaceTemperature(*fineSnapshot);
        const double differenceKelvin = std::abs(singleTemperature - fineTemperature);
        const double relativeDifference = differenceKelvin / std::max(fineTemperature, 1.0);
        std::printf("  [Strang splitting] 1x1Myr T_surf=%.3f K | 10x100kyr T_surf=%.3f K | |delta|=%.3f K (%.2f%%)\n",
                    singleTemperature, fineTemperature, differenceKelvin, relativeDifference * 100.0);
        ok &= checkFailure(relativeDifference < 0.015,
                           "Strang splitting matches 1x1Myr vs 10x100kyr within < 1.5% relative temperature error");

        // Trace multi-Myr core differentiation across steps 0, 1, 2, 5, 10, 20 Myr.
        auto evolved = *initialized;
        for (int stepIndex = 0; stepIndex <= 20; ++stepIndex) {
            if (stepIndex == 0 || stepIndex == 1 || stepIndex == 2 || stepIndex == 5 || stepIndex == 10 ||
                stepIndex == 20) {
                const auto& fields = *evolved->sample->matter->fields;
                const auto& reference = evolved->sample->matter->reference;
                const double coreZoneIron = computeZoneIronFraction(fields, 0U, 1U, true);
                const double layerTwoIron = computeZoneIronFraction(fields, 2U, 2U, false);
                const double layerThreeIron = computeZoneIronFraction(fields, 3U, 3U, false);
                const double layerFourIron = computeZoneIronFraction(fields, 4U, 4U, false);
                const double surfaceIron = computeZoneIronFraction(fields, 7U, 7U, false);
                std::printf("  [Diff %2d Myr] T_surf=%6.2f K | core(0-1)=%5.2f%% L2=%5.2f%% L3=%5.2f%% L4=%5.2f%% "
                            "L7=%5.2f%% | relief=%5.2f km | P_c=%.1f GPa\n",
                            stepIndex, computeMeanSurfaceTemperature(*evolved), coreZoneIron * 100.0,
                            layerTwoIron * 100.0, layerThreeIron * 100.0, layerFourIron * 100.0, surfaceIron * 100.0,
                            (reference.maximumSurfaceRadiusMeters - reference.minimumSurfaceRadiusMeters) * 1.0e-3,
                            evolved->material[0].pressurePascals * 1.0e-9);
            }
            if (stepIndex < 20) {
                const auto prepared = simulation::time::prepareDeepTimeSample(evolved->sample->time).value();
                evolved = planetRun::PlanetModel::advance(*evolved, prepared, workQueue).value();
            }
        }
    }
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
        const double initialBulkMagmaTemperatureKelvin =
            initialStatus.snapshot->material[initialSurfaceReading.cellIndex].temperatureKelvin;
        ok &= checkFailure(initialSurfaceReading.occupied && !initialSurfaceReading.isCentralCore &&
                               initialSurfaceReading.temperatureKelvin > 700.0 &&
                               initialSurfaceReading.liquidMassFraction > 0.70 &&
                               initialBulkMagmaTemperatureKelvin > 1850.0,
                           "initial step-0 surface has hot radiating magma-ocean chill skin (>700 K) over >1850 K "
                           "molten magma");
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
        const auto componentLaws = simulation::thermodynamics::defaultComponentLaws();
        std::map<std::uint32_t, double> familyMassDeltaKilograms;
        double totalMassDeltaKilograms = 0.0;
        for (const auto& massDelta : balance.components) {
            totalMassDeltaKilograms += massDelta.kilograms;
            const auto* equation =
                simulation::thermodynamics::findMaterialEquationOfState(componentLaws, massDelta.component);
            const std::uint32_t familyKey = (equation != nullptr && equation->conservedChemicalFamily != 0U)
                                                ? equation->conservedChemicalFamily
                                                : (1000U + massDelta.component);
            familyMassDeltaKilograms[familyKey] += massDelta.kilograms;
        }
        ok &= checkFailure(std::abs(totalMassDeltaKilograms) / totalPlanetaryMass < 1.0e-13,
                           "Coupled Deep Time step conserves total planetary mass to < 1e-13");
        for (const auto& [familyKey, familyDeltaKilograms] : familyMassDeltaKilograms) {
            static_cast<void>(familyKey);
            ok &= checkFailure(std::abs(familyDeltaKilograms) / totalPlanetaryMass < 1.0e-13,
                               "Coupled Deep Time step conserves every chemical family mass to < 1e-13");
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
        // After 1.142 Gyr cooling, outer radiating surface skin settles into solid planetary radiative equilibrium
        // (150..350 K, >400 K below the initial molten chill skin) with 100% solid refractory rock (only trace 0.1 wt%
        // elemental sulfur with T_melt = 388.36 K melts in the warm ~700-900 K 95 km bulk layer).
        double refractoryLiquidMass = 0.0;
        double refractoryTotalMass = 0.0;
        for (const auto& phase : surfaceReading.components) {
            if (phase.component != simulation::thermodynamics::sulfurComponent) {
                refractoryTotalMass += phase.solidMassKilograms + phase.liquidMassKilograms;
                refractoryLiquidMass += phase.liquidMassKilograms;
            }
        }
        const double refractoryLiquidFraction =
            refractoryTotalMass > 0.0 ? (refractoryLiquidMass / refractoryTotalMass) : 0.0;
        ok &= checkFailure(surfaceReading.occupied && !surfaceReading.isCentralCore &&
                               surfaceReading.temperatureKelvin > 150.0 && surfaceReading.temperatureKelvin < 350.0 &&
                               surfaceReading.temperatureKelvin < initialSurfaceTemperatureKelvin - 400.0 &&
                               refractoryLiquidFraction < 1.0e-6 && surfaceReading.liquidMassFraction < 0.002 &&
                               surfaceReading.gravityMetersPerSecondSquared > 5.0,
                           "cooled surface inspection returns solidified lithospheric readings");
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

        auto legacySchema = *encoded;
        legacySchema[20] = std::byte{12}; // productionGraphSchema version 12 (pre-crustalSurface archive parity)
        ok &= checkFailure(!planetRestoration::decode(legacySchema, 99U).has_value(),
                           "Archive rejects legacy productionGraphSchema v12 cleanly");

        const auto restored = planetRestoration::decode(*encoded, 99U);
        ok &= checkFailure(
            restored.has_value() && restored->snapshot != nullptr &&
                restored->snapshot->sample->time == stepOne.snapshot->sample->time &&
                restored->snapshot->sample->matter->fields->revision == 2U &&
                restored->snapshot->sample->matter->fields->internalEnergyJoules ==
                    stepOne.snapshot->sample->matter->fields->internalEnergyJoules &&
                restored->snapshot->sample->continuation.morphologyMemory != nullptr &&
                restored->snapshot->sample->continuation == stepOne.snapshot->sample->continuation &&
                restored->snapshot->tectonicSurface != nullptr && stepOne.snapshot->tectonicSurface != nullptr &&
                *restored->snapshot->tectonicSurface == *stepOne.snapshot->tectonicSurface &&
                restored->snapshot->crustalSurface != nullptr && stepOne.snapshot->crustalSurface != nullptr &&
                *restored->snapshot->crustalSurface == *stepOne.snapshot->crustalSurface,
            "PlanetRestoration::decode round-trips cooled Voronoi snapshot, morphology, tectonicSurface, and "
            "crustalSurface bitwise");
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

                    // Addendum #3 P0: Exact Save/Load physical parity at 1 Myr (Seed 42, L=4, 2,562 cols, 0 extra
                    // steps) AND bitwise-identical 1 Myr -> 2 Myr continuation!
                    if (level == 4U && steppedTwo) {
                        const planetRun::Status oneMegayearStatus{
                            (*stepped)->runIdentity,
                            benchConfig,
                            1U,
                            planetRun::Phase::paused,
                            {},
                            *stepped,
                            planetRun::Revision{(*stepped)->runIdentity, (*stepped)->sample->matter->fields->revision,
                                                (*stepped)->sample->time},
                        };
                        const auto archiveBytes = planetRestoration::encode(oneMegayearStatus);
                        ok &= checkFailure(archiveBytes.has_value(), "1 Myr Seed 42 L=4 archive encode succeeds");
                        if (archiveBytes) {
                            const auto decodedStatus = planetRestoration::decode(*archiveBytes, 777U);
                            ok &= checkFailure(decodedStatus.has_value() && decodedStatus->snapshot != nullptr,
                                               "1 Myr Seed 42 L=4 archive decode succeeds");
                            if (decodedStatus && decodedStatus->snapshot) {
                                const auto& original = **stepped;
                                const auto& restored = *decodedStatus->snapshot;
                                const auto& grid = *original.sample->matter->grid;
                                const double radiusMeters = original.sample->matter->reference.meanSurfaceRadiusMeters;
                                bool parityOk =
                                    original.sample->matter->fields->internalEnergyJoules ==
                                        restored.sample->matter->fields->internalEnergyJoules &&
                                    original.sample->matter->fields->surfaceRadiusMeters ==
                                        restored.sample->matter->fields->surfaceRadiusMeters &&
                                    original.sample->matter->fields->components ==
                                        restored.sample->matter->fields->components &&
                                    original.sample->continuation == restored.sample->continuation &&
                                    original.tectonicSurface != nullptr && restored.tectonicSurface != nullptr &&
                                    *original.tectonicSurface == *restored.tectonicSurface &&
                                    original.crustalSurface != nullptr && restored.crustalSurface != nullptr &&
                                    *original.crustalSurface == *restored.crustalSurface;
                                double maximumHeatFluxDifference = 0.0;
                                double maximumTemperatureDifference = 0.0;
                                std::uint32_t faultColumn = 0U;
                                std::uint32_t ventColumn = 1016U < grid.totalCellCount ? 1016U : 0U;
                                std::uint32_t moltenColumn = 0U;
                                if (original.tectonicSurface && restored.tectonicSurface) {
                                    for (std::uint32_t columnIndex = 0U; columnIndex < grid.totalCellCount;
                                         ++columnIndex) {
                                        const double heatFluxDifference =
                                            std::abs(original.tectonicSurface->columns[columnIndex]
                                                         .convectiveHeatFluxWattsPerSquareMeter -
                                                     restored.tectonicSurface->columns[columnIndex]
                                                         .convectiveHeatFluxWattsPerSquareMeter);
                                        maximumHeatFluxDifference =
                                            std::max(maximumHeatFluxDifference, heatFluxDifference);
                                        if (original.tectonicSurface->columns[columnIndex].faultRegime !=
                                            simulation::crustalTectonics::FaultRegime::none) {
                                            faultColumn = columnIndex;
                                        }
                                        if (original.tectonicSurface->columns[columnIndex]
                                                .volcanicEruptionRateMetersPerSecond > 0.0) {
                                            ventColumn = columnIndex;
                                        }
                                        const auto originalProperties =
                                            surfaceExplorer::readSurfaceColumnProperties(original, columnIndex);
                                        const auto restoredProperties =
                                            surfaceExplorer::readSurfaceColumnProperties(restored, columnIndex);
                                        maximumTemperatureDifference =
                                            std::max(maximumTemperatureDifference,
                                                     std::abs(originalProperties.temperatureKelvin -
                                                              restoredProperties.temperatureKelvin));
                                        if (originalProperties.liquidFraction > 0.1) {
                                            moltenColumn = columnIndex;
                                        }
                                    }
                                }
                                const auto originalRelief = surfaceExplorer::prepareSurfaceRelief(original);
                                const auto restoredRelief = surfaceExplorer::prepareSurfaceRelief(restored);
                                double maximumGroundElevationDifference = 0.0;
                                for (const std::uint32_t probeColumn : {1016U, ventColumn, faultColumn, moltenColumn}) {
                                    if (probeColumn >= grid.totalCellCount) {
                                        continue;
                                    }
                                    const auto direction = grid.cellDirections[probeColumn];
                                    surfaceExplorer::SurfaceExplorer explorer{};
                                    explorer.up = glm::normalize(glm::dvec3{
                                        direction.coordinateX, direction.coordinateY, direction.coordinateZ});
                                    const double originalGround =
                                        surfaceExplorer::readSurfaceExplorerGroundElevationMeters(
                                            explorer, radiusMeters, originalRelief.get());
                                    const double restoredGround =
                                        surfaceExplorer::readSurfaceExplorerGroundElevationMeters(
                                            explorer, radiusMeters, restoredRelief.get());
                                    maximumGroundElevationDifference = std::max(
                                        maximumGroundElevationDifference, std::abs(originalGround - restoredGround));
                                }
                                ok &= checkFailure(
                                    parityOk && maximumHeatFluxDifference == 0.0 &&
                                        maximumTemperatureDifference == 0.0 && maximumGroundElevationDifference == 0.0,
                                    "1 Myr Seed 42 encode->decode preserves fields, states, tectonicSurface, "
                                    "convectiveHeatFlux (0.0 W/m^2), temperature (0.0 K), and ground elevation (0.0 "
                                    "m)");
                                auto restoredStepTwo =
                                    planetRun::PlanetModel::advance(restored, *preparedTwo, benchmarkQueue);
                                ok &= checkFailure(
                                    restoredStepTwo.has_value() &&
                                        (*restoredStepTwo)->sample->matter->fields->internalEnergyJoules ==
                                            (*steppedTwo)->sample->matter->fields->internalEnergyJoules &&
                                        (*restoredStepTwo)->sample->matter->fields->surfaceRadiusMeters ==
                                            (*steppedTwo)->sample->matter->fields->surfaceRadiusMeters &&
                                        (*restoredStepTwo)->sample->matter->fields->components ==
                                            (*steppedTwo)->sample->matter->fields->components &&
                                        (*restoredStepTwo)->sample->continuation ==
                                            (*steppedTwo)->sample->continuation &&
                                        (*restoredStepTwo)->tectonicSurface != nullptr &&
                                        (*steppedTwo)->tectonicSurface != nullptr &&
                                        *(*restoredStepTwo)->tectonicSurface == *(*steppedTwo)->tectonicSurface &&
                                        (*restoredStepTwo)->crustalSurface != nullptr &&
                                        (*steppedTwo)->crustalSurface != nullptr &&
                                        *(*restoredStepTwo)->crustalSurface == *(*steppedTwo)->crustalSurface,
                                    "Restored 1 Myr Seed 42 advances 1 Myr -> 2 Myr bitwise identically to live run");
                                std::printf("  [Save/Load parity 1 Myr L=4] maxHeatFluxDiff=%.3e W/m^2 | "
                                            "maxTempDiff=%.3e K | maxGroundDiff=%.3e m | 1->2 Myr bitwise=OK\n",
                                            maximumHeatFluxDifference, maximumTemperatureDifference,
                                            maximumGroundElevationDifference);
                            }
                        }
                    }
                }
            }
            const double initMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
            const double stepMs = std::chrono::duration<double, std::milli>(t3 - t2).count();
            std::printf("  [Voronoi level %u | %u cols | %zu cells] init: %.2f ms | step1: %.2f ms | step2: %.2f ms\n",
                        level, (*init)->sample->matter->grid->totalCellCount,
                        world::cellCount(*(*init)->sample->matter->fields), initMs, stepMs, stepTwoMs);
        }
    }

    // 6. Verify production L=5 default and A12 grid resolution unlock (L=6 and L=7 accepted; L=8 rejected).
    {
        planetRun::Configuration defaultConfiguration{};
        ok &= checkFailure(defaultConfiguration.surfaceRefinements == 5U,
                           "Default planetary subdivision is production L=5 (10,242 3D cols + L=7 2D crust)");
        planetRun::Configuration levelSixConfiguration = defaultConfiguration;
        levelSixConfiguration.surfaceRefinements = 6U;
        ok &= checkFailure(planetRun::checkConfiguration(levelSixConfiguration).has_value(),
                           "A12: L=6 (40,962 cols) configuration accepted");
        planetRun::Configuration levelSevenConfiguration = defaultConfiguration;
        levelSevenConfiguration.surfaceRefinements = 7U;
        ok &= checkFailure(planetRun::checkConfiguration(levelSevenConfiguration).has_value(),
                           "A12: L=7 (163,842 cols) configuration accepted");
        planetRun::Configuration levelEightConfiguration = defaultConfiguration;
        levelEightConfiguration.surfaceRefinements = 8U;
        ok &= checkFailure(!planetRun::checkConfiguration(levelEightConfiguration).has_value(),
                           "A12: L=8 above maximumPlanetarySubdivisionLevel rejected cleanly");
    }

    // 7. Verify Year-0 molten start, short-timescale magma retention, Strang splitting convergence & differentiation.
    ok &= checkStrangSplittingAndMagmaEvolution();

    return ok;
}

} // namespace derivean::engine::test
