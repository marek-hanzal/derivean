#include "planet-chronology/fn/ClassifyGeologicalEon.hpp"
#include "planet-conservation/fn/ComputePlanetConservationLedger.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::simulation::test {
namespace {

void requireCondition(int& failureCount, bool condition, const char* description) {
    if (!condition) {
        std::fprintf(stderr, "[FAIL] %s\n", description);
        ++failureCount;
    } else {
        std::printf("[PASS] %s\n", description);
    }
}

} // namespace

int runPlanetConservationAndEonTests() {
    using namespace chronology;
    using namespace planetConservation;
    int failureCount = 0;

    const auto clockAtYears = [](double years) {
        return time::makeSimulationClock(years * secondsPerJulianYear);
    };
    const auto oneSecondBefore = [](const time::SimulationClock& boundary) {
        return time::advanceSimulationClock(boundary, -1.0);
    };
    const bool eonsValid =
        classifyGeologicalEon(clockAtYears(0.0)) == GeologicalEon::Hadean &&
        geologicalEonName(GeologicalEon::Hadean) == "Hadean" &&
        classifyGeologicalEon(oneSecondBefore(archeanStartClock)) == GeologicalEon::Hadean &&
        classifyGeologicalEon(archeanStartClock) == GeologicalEon::Archean &&
        classifyGeologicalEon(clockAtYears(480'000'000.0)) == GeologicalEon::Archean &&
        geologicalEonName(GeologicalEon::Archean) == "Archean" &&
        classifyGeologicalEon(oneSecondBefore(proterozoicStartClock)) == GeologicalEon::Archean &&
        classifyGeologicalEon(proterozoicStartClock) == GeologicalEon::Proterozoic &&
        geologicalEonName(GeologicalEon::Proterozoic) == "Proterozoic" &&
        classifyGeologicalEon(oneSecondBefore(phanerozoicStartClock)) == GeologicalEon::Proterozoic &&
        classifyGeologicalEon(phanerozoicStartClock) == GeologicalEon::Phanerozoic &&
        classifyGeologicalEon(planetGenerationEnd) == GeologicalEon::Phanerozoic &&
        geologicalEonName(GeologicalEon::Phanerozoic) == "Phanerozoic";
    requireCondition(failureCount, eonsValid,
        "Geological eon classification matches ICS 2024 boundaries (4031/2500/538.8 Ma BP) to 1-second split-clock precision");

    const bool progressValid =
        computePlanetGenerationProgressFraction(clockAtYears(-10.0)) == 0.0 &&
        computePlanetGenerationProgressFraction(clockAtYears(0.0)) == 0.0 &&
        std::abs(computePlanetGenerationProgressFraction(clockAtYears(2'250'000'000.0)) - 0.5) < 1.0e-12 &&
        computePlanetGenerationProgressFraction(planetGenerationEnd) == 1.0 &&
        computePlanetGenerationProgressFraction(clockAtYears(5'000'000'000.0)) == 1.0;
    requireCondition(failureCount, progressValid,
        "Generation progress fraction maps [0, 4.5 Gyr] monotonically onto [0, 1] with exact clamping");

    const auto& sphereGrid = postImpact::postImpactPlanetGrid();
    postImpact::PostImpactPlanetCooling zeroOriginCooling{};
    const PlanetConservationLedger originLedger = computePlanetConservationLedger(zeroOriginCooling, sphereGrid);

    postImpact::PostImpactPlanetCooling zeroRadiationLeakCooling{};
    zeroRadiationLeakCooling.absorbedEnergyJoules = 1.0;
    const PlanetConservationLedger zeroRadiationLeakLedger =
        computePlanetConservationLedger(zeroRadiationLeakCooling, sphereGrid);

    postImpact::PostImpactPlanetCooling nonFiniteCooling{};
    nonFiniteCooling.radiatedEnergyJoules = std::numeric_limits<double>::quiet_NaN();
    const PlanetConservationLedger nonFiniteLedger = computePlanetConservationLedger(nonFiniteCooling, sphereGrid);

    postImpact::PostImpactPlanetCooling balancedCooling{};
    balancedCooling.radiatedEnergyJoules = 1.0e32;
    balancedCooling.absorbedEnergyJoules = 0.25 * balancedCooling.radiatedEnergyJoules;
    balancedCooling.storedEnergyLossJoules = 0.75 * balancedCooling.radiatedEnergyJoules;
    balancedCooling.solidLidVolumeChangeCubicMeters = -1.5e16;
    for (std::size_t regionIndex = 0U; regionIndex < balancedCooling.surfaceTemperaturesKelvin.size(); ++regionIndex) {
        balancedCooling.surfaceTemperaturesKelvin[regionIndex] = 280.0 + static_cast<double>(regionIndex);
    }
    const PlanetConservationLedger balancedLedger = computePlanetConservationLedger(balancedCooling, sphereGrid);

    double expectedAreaWeightedSum = 0.0;
    for (std::size_t regionIndex = 0U; regionIndex < sphereGrid.cellAreasSquareMeters.size(); ++regionIndex) {
        expectedAreaWeightedSum += balancedCooling.surfaceTemperaturesKelvin[regionIndex] * sphereGrid.cellAreasSquareMeters[regionIndex];
    }
    const double expectedMeanKelvin = expectedAreaWeightedSum / sphereGrid.totalSurfaceAreaSquareMeters;

    postImpact::PostImpactPlanetCooling driftedCooling = balancedCooling;
    driftedCooling.storedEnergyLossJoules = balancedCooling.storedEnergyLossJoules + 1.0e-8 * balancedCooling.radiatedEnergyJoules;
    const PlanetConservationLedger driftedLedger = computePlanetConservationLedger(driftedCooling, sphereGrid);

    const bool ledgerValid =
        originLedger.energyBalanceWithinTolerance &&
        originLedger.relativeEnergyBalanceResidual == 0.0 &&
        !zeroRadiationLeakLedger.energyBalanceWithinTolerance &&
        zeroRadiationLeakLedger.energyBalanceResidualJoules == 1.0 &&
        !nonFiniteLedger.energyBalanceWithinTolerance &&
        std::isnan(nonFiniteLedger.relativeEnergyBalanceResidual) &&
        balancedLedger.energyBalanceResidualJoules == 0.0 &&
        balancedLedger.relativeEnergyBalanceResidual == 0.0 &&
        balancedLedger.energyBalanceWithinTolerance &&
        balancedLedger.minimumSurfaceTemperatureKelvin == 280.0 &&
        balancedLedger.maximumSurfaceTemperatureKelvin == 280.0 + static_cast<double>(balancedCooling.surfaceTemperaturesKelvin.size() - 1U) &&
        std::abs(balancedLedger.areaWeightedMeanSurfaceTemperatureKelvin - expectedMeanKelvin) < 1.0e-12 &&
        balancedLedger.solidLidVolumeChangeCubicMeters == -1.5e16 &&
        !driftedLedger.energyBalanceWithinTolerance &&
        std::abs(driftedLedger.relativeEnergyBalanceResidual - 1.0e-8) < 1.0e-12;
    requireCondition(failureCount, ledgerValid,
        "Planet conservation ledger validates origin zero, rejects zero-radiation leaks and NaN, and flags residual drift");

    return failureCount;
}

} // namespace derivean::simulation::test
