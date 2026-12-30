#include "planet-run/PlanetEngineTests.hpp"

#include "planet-diagnostics/fn/ReadPlanetInventory.hpp"
#include "planet-run/SurfaceLandingAvailabilityTests.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "sample-time/schema/ExactSeconds.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <thread>

namespace derivean::engine::test {
namespace {

[[nodiscard]] planetRun::Status waitUntilPausedAtStep(planetRun::PlanetRun& run, std::uint64_t expectedStep) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(10);
    while (std::chrono::steady_clock::now() < deadline) {
        auto status = run.read();
        if (status.snapshot && status.phase == planetRun::Phase::paused && status.snapshot->sample &&
            status.snapshot->sample->time.step >= expectedStep) {
            return status;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return run.read();
}

} // namespace

bool checkPlanetEngine() {
    planetRun::PlanetRun run;
    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 0U;

    if (!run.start(configuration)) {
        std::fprintf(stderr, "[FAIL] PlanetEngineTests: failed to start Seed 42 L=2\n");
        return false;
    }
    const auto initialStatus = waitUntilPausedAtStep(run, 0U);
    if (!initialStatus.snapshot || !initialStatus.snapshot->columns() ||
        initialStatus.snapshot->columns()->columnCount() != 162U) {
        std::fprintf(stderr, "[FAIL] PlanetEngineTests: missing initial 162-column snapshot\n");
        return false;
    }

    const auto initialInventory = planetDiagnostics::readPlanetInventory(initialStatus.snapshot->columns());
    if (!initialInventory.material || !initialInventory.thermodynamics) {
        std::fprintf(stderr, "[FAIL] PlanetEngineTests: initial material or thermodynamics inventory unavailable\n");
        return false;
    }
    const double initialMass = initialInventory.material->massKilograms;
    double initialComponentSum = 0.0;
    for (const auto& component : initialInventory.material->componentMasses) {
        initialComponentSum += component.kilograms;
    }
    if (std::abs(initialComponentSum - initialMass) > 1.0e-12 * initialMass) {
        std::fprintf(stderr,
                     "[FAIL] PlanetEngineTests: initial component sum (%.6e) disagrees with total mass (%.6e)\n",
                     initialComponentSum, initialMass);
        return false;
    }

    const auto computeExpectedMassWeightedTemperature = [](const simulation::planetColumns::PlanetColumns& columns,
                                                           double totalMassKilograms) noexcept {
        double weightedTemperature = columns.core.massKilograms * columns.core.temperatureKelvin;
        double weightedSurfaceTemperature = 0.0;
        double weightedMantleTemperature = 0.0;
        double totalSolidAngle = 0.0;
        const auto& solidAngles = columns.grid->cellSolidAnglesSteradians;
        for (std::uint32_t columnIndex = 0U; columnIndex < columns.columnCount(); ++columnIndex) {
            const double crustMass = columns.basaltMassKilograms[columnIndex] +
                                     columns.felsicMassKilograms[columnIndex] +
                                     columns.surfaceIronMassKilograms[columnIndex];
            const double vegetationCarbonMass = columnIndex < columns.vegetationCarbonMassKilograms.size()
                                                    ? std::max(0.0, columns.vegetationCarbonMassKilograms[columnIndex])
                                                    : 0.0;
            weightedTemperature +=
                columns.mantleMassKilograms[columnIndex] * columns.mantleTemperatureKelvin[columnIndex] +
                crustMass * columns.crustTemperatureKelvin[columnIndex] +
                (columns.waterMassKilograms[columnIndex] + vegetationCarbonMass) *
                    columns.surfaceTemperatureKelvin[columnIndex];
            weightedSurfaceTemperature += solidAngles[columnIndex] * columns.surfaceTemperatureKelvin[columnIndex];
            weightedMantleTemperature += solidAngles[columnIndex] * columns.mantleTemperatureKelvin[columnIndex];
            totalSolidAngle += solidAngles[columnIndex];
        }
        const double meanSurfaceTemperature =
            totalSolidAngle > 0.0 ? (weightedSurfaceTemperature / totalSolidAngle) : 0.0;
        const double meanMantleTemperature =
            totalSolidAngle > 0.0 ? (weightedMantleTemperature / totalSolidAngle) : 0.0;
        const auto& atmosphere = columns.atmosphere;
        const double mantleVolatileMass = atmosphere.mantleWaterMassKilograms +
                                          atmosphere.mantleCarbonDioxideMassKilograms +
                                          atmosphere.mantleNitrogenMassKilograms;
        const double surfaceVolatileAndGasMass =
            atmosphere.crustCarbonateCarbonDioxideMassKilograms + atmosphere.buriedOrganicCarbonMassKilograms +
            atmosphere.crustalOxidizedOxygenMassKilograms + atmosphere.condensedSurfaceWaterMassKilograms +
            atmosphere.totalAtmosphericGasMassKilograms();
        weightedTemperature +=
            mantleVolatileMass * meanMantleTemperature + surfaceVolatileAndGasMass * meanSurfaceTemperature;
        return weightedTemperature / totalMassKilograms;
    };
    const double expectedInitialMeanTemperature =
        computeExpectedMassWeightedTemperature(*initialStatus.snapshot->columns(), initialMass);
    const double observedInitialMeanTemperature = initialInventory.thermodynamics->temperatureKelvin.massWeightedMean;
    if (std::abs(observedInitialMeanTemperature - expectedInitialMeanTemperature) > 1.0e-6 ||
        observedInitialMeanTemperature < initialInventory.thermodynamics->temperatureKelvin.minimum ||
        observedInitialMeanTemperature > initialInventory.thermodynamics->temperatureKelvin.maximum) {
        std::fprintf(stderr,
                     "[FAIL] PlanetEngineTests: initial mass-weighted mean temperature (%.6f K) disagrees with "
                     "all-reservoir sum (%.6f K)\n",
                     observedInitialMeanTemperature, expectedInitialMeanTemperature);
        return false;
    }

    // Advance 5 Deep Time steps (5 Myr).
    if (!run.runTo(5U)) {
        std::fprintf(stderr, "[FAIL] PlanetEngineTests: runTo(5) failed\n");
        return false;
    }
    const auto steppedStatus = waitUntilPausedAtStep(run, 5U);
    if (!steppedStatus.snapshot || !steppedStatus.snapshot->sample || steppedStatus.snapshot->sample->time.step != 5U ||
        steppedStatus.snapshot->revision() != 6U) {
        std::fprintf(stderr, "[FAIL] PlanetEngineTests: did not reach step 5 / revision 6\n");
        return false;
    }

    const auto steppedInventory = planetDiagnostics::readPlanetInventory(steppedStatus.snapshot->columns());
    if (!steppedStatus.snapshot->lastInterval || !steppedStatus.snapshot->lastInterval->endpointBalance ||
        !std::isfinite(steppedStatus.snapshot->lastInterval->endpointBalance->internalEnergyJoules)) {
        std::fprintf(stderr, "[FAIL] PlanetEngineTests: missing or non-finite committed interval endpoint balance\n");
        return false;
    }
    const auto* steppedColumns = steppedStatus.snapshot->columns();
    const double expectedMass =
        initialMass + (steppedColumns != nullptr
                           ? ((steppedColumns->bolideLedger.totalIronAccretedMassKilograms() +
                               steppedColumns->bolideLedger.totalSilicateAccretedMassKilograms() +
                               steppedColumns->bolideLedger.totalVolatileAccretedMassKilograms()) -
                              (steppedColumns->atmosphere.cumulativeEscapedWaterMassKilograms +
                               steppedColumns->atmosphere.cumulativeEscapedCarbonDioxideMassKilograms +
                               steppedColumns->atmosphere.cumulativeEscapedNitrogenMassKilograms +
                               steppedColumns->atmosphere.cumulativeEscapedOxygenMassKilograms +
                               steppedColumns->atmosphere.cumulativeEscapedSilicateVaporMassKilograms))
                           : 0.0);
    if (!steppedInventory.material ||
        std::abs(steppedInventory.material->massKilograms - expectedMass) > 1.0e-12 * initialMass) {
        std::fprintf(stderr, "[FAIL] PlanetEngineTests: mass drifted across 5 Myr run\n");
        return false;
    }
    double steppedComponentSum = 0.0;
    for (const auto& component : steppedInventory.material->componentMasses) {
        steppedComponentSum += component.kilograms;
    }
    if (std::abs(steppedComponentSum - steppedInventory.material->massKilograms) > 1.0e-12 * initialMass) {
        std::fprintf(stderr,
                     "[FAIL] PlanetEngineTests: stepped component sum (%.6e) disagrees with total mass (%.6e)\n",
                     steppedComponentSum, steppedInventory.material->massKilograms);
        return false;
    }
    if (!steppedInventory.thermodynamics || steppedColumns == nullptr) {
        std::fprintf(stderr, "[FAIL] PlanetEngineTests: stepped thermodynamics unavailable\n");
        return false;
    }
    const double expectedSteppedMeanTemperature =
        computeExpectedMassWeightedTemperature(*steppedColumns, steppedInventory.material->massKilograms);
    const double observedSteppedMeanTemperature = steppedInventory.thermodynamics->temperatureKelvin.massWeightedMean;
    if (std::abs(observedSteppedMeanTemperature - expectedSteppedMeanTemperature) > 1.0e-6 ||
        observedSteppedMeanTemperature < steppedInventory.thermodynamics->temperatureKelvin.minimum ||
        observedSteppedMeanTemperature > steppedInventory.thermodynamics->temperatureKelvin.maximum) {
        std::fprintf(stderr,
                     "[FAIL] PlanetEngineTests: stepped mass-weighted mean temperature (%.6f K) disagrees with "
                     "all-reservoir sum (%.6f K)\n",
                     observedSteppedMeanTemperature, expectedSteppedMeanTemperature);
        return false;
    }

    // Verify radial inspection across surface basalt, mantle, central core, and vacuum.
    const auto& snapshot = *steppedStatus.snapshot;
    const double referenceRadius = snapshot.columns()->parameters.referenceRadiusMeters;
    const auto baseSelection = planetView::selectAtPosition(snapshot, core::Vector3Double{referenceRadius, 0.0, 0.0});
    if (!baseSelection) {
        std::fprintf(stderr, "[FAIL] PlanetEngineTests: selectAtPosition failed\n");
        return false;
    }
    const auto surfaceSelection = planetView::selectAtDepth(snapshot, *baseSelection, 0.0);
    if (!surfaceSelection) {
        std::fprintf(stderr, "[FAIL] PlanetEngineTests: selectAtDepth(0) failed\n");
        return false;
    }
    const auto surfaceReading = planetView::inspectPosition(snapshot, surfaceSelection->positionMeters);
    const auto mantleReading =
        planetView::inspectPosition(snapshot, core::Vector3Double{referenceRadius - 200'000.0, 0.0, 0.0});
    const auto coreReading = planetView::inspectPosition(snapshot, core::Vector3Double{0.0, 0.0, 0.0});
    const auto vacuumReading =
        planetView::inspectPosition(snapshot, core::Vector3Double{referenceRadius + 2.0e6, 0.0, 0.0});
    if (!surfaceReading.occupied || !mantleReading.occupied || !coreReading.occupied || !coreReading.isCentralCore ||
        vacuumReading.occupied) {
        std::fprintf(stderr, "[FAIL] PlanetEngineTests: radial position inspection mismatch\n");
        return false;
    }

    // Verify Day Time enter -> advance 3600 s -> return to Deep Time preserves exact clock & mass.
    if (!run.enterDayTime()) {
        std::fprintf(stderr, "[FAIL] PlanetEngineTests: enterDayTime failed\n");
        return false;
    }
    const auto dayTimeStatus = waitUntilPausedAtStep(run, 5U);
    if (!dayTimeStatus.snapshot || !dayTimeStatus.snapshot->sample ||
        dayTimeStatus.snapshot->sample->time.mode != simulation::time::TimeMode::DayTime) {
        std::fprintf(stderr, "[FAIL] PlanetEngineTests: not in dayTime mode\n");
        return false;
    }
    if (!run.advanceDayTime(simulation::time::ExactSeconds{3600})) {
        std::fprintf(stderr, "[FAIL] PlanetEngineTests: advanceDayTime failed\n");
        return false;
    }
    const auto afterDayStep = waitUntilPausedAtStep(run, 5U);
    if (!afterDayStep.snapshot || afterDayStep.snapshot->revision() <= dayTimeStatus.snapshot->revision()) {
        std::fprintf(stderr, "[FAIL] PlanetEngineTests: dayTime advance did not publish revision\n");
        return false;
    }
    if (!run.returnToDeepTime()) {
        std::fprintf(stderr, "[FAIL] PlanetEngineTests: returnToDeepTime failed\n");
        return false;
    }
    const auto returnedStatus = waitUntilPausedAtStep(run, 5U);
    if (!returnedStatus.snapshot || !returnedStatus.snapshot->sample ||
        returnedStatus.snapshot->sample->time.mode != simulation::time::TimeMode::DeepTime) {
        std::fprintf(stderr, "[FAIL] PlanetEngineTests: did not return to deepTime\n");
        return false;
    }
    return checkSurfaceLandingAvailabilityRules(returnedStatus);
}

} // namespace derivean::engine::test
