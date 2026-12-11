#include "planet-chronology/fn/ClassifyGeologicalEon.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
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

int runPlanetChronologyTests() {
    using namespace chronology;
    int failureCount = 0;

    const auto clockAtYears = [](double years) {
        return time::makeSimulationClock(years * secondsPerJulianYear);
    };
    const auto oneSecondBefore = [](const time::SimulationClock& boundary) {
        return time::advanceSimulationClock(boundary, -1.0);
    };
    // Independent absolute ICS 2024 boundary checks (537 / 2,068 / 4,029.2 Myr from 4.568 Gyr horizon).
    const auto independentArcheanBoundary = clockAtYears(537'000'000.0);
    const auto independentProterozoicBoundary = clockAtYears(2'068'000'000.0);
    const auto independentPhanerozoicBoundary = clockAtYears(4'029'200'000.0);
    const bool eonsValid =
        classifyGeologicalEon(clockAtYears(0.0)) == GeologicalEon::Hadean &&
        geologicalEonName(GeologicalEon::Hadean) == "Hadean" &&
        classifyGeologicalEon(oneSecondBefore(independentArcheanBoundary)) == GeologicalEon::Hadean &&
        classifyGeologicalEon(independentArcheanBoundary) == GeologicalEon::Archean &&
        classifyGeologicalEon(clockAtYears(550'000'000.0)) == GeologicalEon::Archean &&
        geologicalEonName(GeologicalEon::Archean) == "Archean" &&
        classifyGeologicalEon(oneSecondBefore(independentProterozoicBoundary)) == GeologicalEon::Archean &&
        classifyGeologicalEon(independentProterozoicBoundary) == GeologicalEon::Proterozoic &&
        geologicalEonName(GeologicalEon::Proterozoic) == "Proterozoic" &&
        classifyGeologicalEon(oneSecondBefore(independentPhanerozoicBoundary)) == GeologicalEon::Proterozoic &&
        classifyGeologicalEon(independentPhanerozoicBoundary) == GeologicalEon::Phanerozoic &&
        classifyGeologicalEon(planetGenerationEnd) == GeologicalEon::Phanerozoic &&
        geologicalEonName(GeologicalEon::Phanerozoic) == "Phanerozoic";
    requireCondition(failureCount, eonsValid,
                     "Geological eon classification matches independent ICS 2024 boundaries (537/2068/4029.2 Myr) to "
                     "1-second precision");

    const bool progressValid =
        computePlanetGenerationProgressFraction(clockAtYears(-10.0)) == 0.0 &&
        computePlanetGenerationProgressFraction(clockAtYears(0.0)) == 0.0 &&
        std::abs(computePlanetGenerationProgressFraction(clockAtYears(2'284'000'000.0)) - 0.5) < 1.0e-12 &&
        computePlanetGenerationProgressFraction(oneSecondBefore(planetGenerationEnd)) < 1.0 &&
        computePlanetGenerationProgressFraction(planetGenerationEnd) == 1.0 &&
        computePlanetGenerationProgressFraction(clockAtYears(5'000'000'000.0)) == 1.0 &&
        !planPlanetAdvance({}, 0.0).has_value() &&
        !planPlanetAdvance({}, std::numeric_limits<double>::quiet_NaN()).has_value() &&
        time::compareSimulationClocks(nextPlanetAdvancePublication(clockAtYears(100'000'000.0), planetGenerationEnd),
                                      independentArcheanBoundary) == 0 &&
        time::compareSimulationClocks(nextPlanetAdvancePublication(clockAtYears(3'500'000'000.0), planetGenerationEnd),
                                      independentPhanerozoicBoundary) == 0;
    requireCondition(failureCount, progressValid,
                     "Generation progress stays strictly <1.0 before 4.568 Gyr and publication milestones align "
                     "exactly with ICS eon boundaries");

    return failureCount;
}

} // namespace derivean::simulation::test
