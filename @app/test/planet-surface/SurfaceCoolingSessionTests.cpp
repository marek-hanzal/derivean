#include "DeepEpochClockBoundaryChecks.hpp"
#include "GpuContractTests.hpp"
#include "SurfaceCoolingSnapshotIdentityChecks.hpp"

#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-clock/service/SurfaceCoolingWorker.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "threading/service/NativeThreadPool.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <array>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <thread>

namespace derivean::application::test {

namespace {

[[nodiscard]] bool sameSecularState(const simulation::secularThermal::SecularThermalPlanetState& first,
                                    const simulation::secularThermal::SecularThermalPlanetState& second) {
    if (first.elapsedSeconds != second.elapsedSeconds || first.cells.size() != second.cells.size() ||
        first.configuration.impactSeed != second.configuration.impactSeed ||
        first.core.coreMantleBoundaryTemperatureKelvin != second.core.coreMantleBoundaryTemperatureKelvin ||
        first.ledger.relativeEnergyBalanceResidual != second.ledger.relativeEnergyBalanceResidual) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < first.cells.size(); ++cellIndex) {
        if (first.cells[cellIndex].surfaceTemperatureKelvin != second.cells[cellIndex].surfaceTemperatureKelvin ||
            first.cells[cellIndex].mantlePotentialTemperatureKelvin !=
                second.cells[cellIndex].mantlePotentialTemperatureKelvin ||
            first.cells[cellIndex].lowerMantlePotentialTemperatureKelvin !=
                second.cells[cellIndex].lowerMantlePotentialTemperatureKelvin ||
            first.cells[cellIndex].mantleConvectionPotentialPascals !=
                second.cells[cellIndex].mantleConvectionPotentialPascals ||
            first.cells[cellIndex].mantleUpwellingVelocityMetersPerSecond !=
                second.cells[cellIndex].mantleUpwellingVelocityMetersPerSecond) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifySupersededRequest() {
    using namespace std::chrono_literals;
    constexpr auto baseSeed = simulation::secularThermal::defaultPlanetImpactSeed;
    constexpr auto alternateSeed = baseSeed + 1U;
    constexpr auto coarseLevel = simulation::sphere::coarsePostImpactSubdivisionLevel;
    SurfaceCoolingWorker worker;
    worker.request({{1'000'000.0 * 365.25 * 86400.0}, baseSeed, coarseLevel, 1U});
    std::this_thread::sleep_for(5ms);
    worker.discardPending();
    // Rounding at the thermal kernel must preserve the exact split clock on the worker reply.
    constexpr simulation::time::SimulationClock replacementClock{0.25, 1.0e-18};
    worker.request({replacementClock, alternateSeed, coarseLevel, 2U});
    const auto timeout = std::chrono::steady_clock::now() + 5s;
    while (std::chrono::steady_clock::now() < timeout) {
        if (const auto snapshot = worker.takeReady()) {
            return simulation::time::areSimulationClocksEqual(snapshot->clock, replacementClock) &&
                   snapshot->secularThermal && snapshot->secularThermal->configuration.impactSeed == alternateSeed &&
                   snapshot->secularThermal->ledger.cumulativeRadiatedEnergyJoules > 0.0;
        }
        std::this_thread::sleep_for(1ms);
    }
    return false;
}

[[nodiscard]] bool verifySecularWorkerPathIndependence() {
    using namespace std::chrono_literals;
    constexpr double yearSeconds = 365.25 * 86400.0;
    constexpr auto baseSeed = simulation::secularThermal::defaultPlanetImpactSeed;
    constexpr auto coarseLevel = simulation::sphere::coarsePostImpactSubdivisionLevel;
    SurfaceCoolingWorker worker;
    const auto waitForSnapshot = [&](const SurfaceCoolingRequest& request) -> std::optional<SurfaceCoolingSnapshot> {
        worker.request(request);
        const auto deadline = std::chrono::steady_clock::now() + 10s;
        while (std::chrono::steady_clock::now() < deadline) {
            if (auto snapshot = worker.takeReady()) {
                return snapshot;
            }
            std::this_thread::sleep_for(1ms);
        }
        return std::nullopt;
    };

    const SurfaceCoolingRequest oneThousandYears{{1000.0 * yearSeconds}, baseSeed, coarseLevel, 1U};
    const SurfaceCoolingRequest fiveHundredYears{{500.0 * yearSeconds}, baseSeed, coarseLevel, 1U};

    const auto direct = waitForSnapshot(oneThousandYears);
    const auto midpoint = waitForSnapshot(fiveHundredYears);
    const auto viaMidpoint = waitForSnapshot(oneThousandYears);

    // Supersede a long 4.5 Gyr secular request mid-flight and confirm the replacement target matches identically.
    worker.request({{4.5e9 * yearSeconds}, baseSeed, coarseLevel, 1U});
    std::this_thread::sleep_for(2ms);
    const auto afterCancel = waitForSnapshot(oneThousandYears);

    return direct && direct->secularThermal && midpoint && midpoint->secularThermal && viaMidpoint &&
           viaMidpoint->secularThermal && afterCancel && afterCancel->secularThermal &&
           sameSecularState(*direct->secularThermal, *viaMidpoint->secularThermal) &&
           sameSecularState(*direct->secularThermal, *afterCancel->secularThermal);
}

[[nodiscard]] bool verifySeededReplay() {
    constexpr auto baseSeed = simulation::secularThermal::defaultPlanetImpactSeed;
    constexpr auto alternateSeed = baseSeed + 1U;
    constexpr auto coarseLevel = simulation::sphere::coarsePostImpactSubdivisionLevel;
    constexpr double oneDaySeconds = 86400.0;
    SurfaceCoolingSession session;
    const SurfaceCoolingRequest initialRequest{{0.0}, alternateSeed, coarseLevel, 1U};
    const auto initial = sampleSurfaceCooling(session, initialRequest);
    const auto evolved = sampleSurfaceCooling(session, {{oneDaySeconds}, alternateSeed, coarseLevel, 1U});
    const auto switched = sampleSurfaceCooling(session, {{oneDaySeconds}, baseSeed, coarseLevel, 1U});
    const auto direct = evaluateSurfaceCooling({{oneDaySeconds}, baseSeed, coarseLevel, 1U});
    const auto restored = sampleSurfaceCooling(session, initialRequest);
    return initial && evolved && switched && direct && restored &&
           initial->configuration.impactSeed == evolved->configuration.impactSeed &&
           evolved->cells.front().surfaceTemperatureKelvin != switched->cells.front().surfaceTemperatureKelvin &&
           sameSecularState(*switched, *direct) && sameSecularState(*restored, *initial);
}

} // namespace

bool verifySurfaceCoolingSession() {
    using namespace engine::threading;
    constexpr auto baseSeed = simulation::secularThermal::defaultPlanetImpactSeed;
    constexpr auto coarseLevel = simulation::sphere::coarsePostImpactSubdivisionLevel;
    constexpr double yearSeconds = 365.25 * 86400.0;

    SurfaceCoolingSession session;
    bool checkpoints = true;
    for (const double ageSeconds : {10.0 * yearSeconds, 50.0 * yearSeconds, 100.0 * yearSeconds, 250.0 * yearSeconds}) {
        const auto current = sampleSurfaceCooling(session, {{ageSeconds}, baseSeed, coarseLevel, 1U});
        const auto replay = evaluateSurfaceCooling({{ageSeconds}, baseSeed, coarseLevel, 1U});
        checkpoints &= current && replay && sameSecularState(*current, *replay);
    }
    if (!session.canonicalState || !session.sampledState) {
        return false;
    }
    const auto beforeSubsteps = session.canonicalState->completedSubstepCount;
    const auto cached = sampleSurfaceCooling(session, {{250.0 * yearSeconds}, baseSeed, coarseLevel, 1U});
    const bool usesCachedState =
        cached && session.canonicalState->completedSubstepCount == beforeSubsteps &&
        cached->meanMantlePotentialTemperatureKelvin == session.sampledState->meanMantlePotentialTemperatureKelvin;

    const double seekAge = 125.0 * yearSeconds;
    const auto sought = sampleSurfaceCooling(session, {{seekAge}, baseSeed, coarseLevel, 1U});
    const auto direct = evaluateSurfaceCooling({{seekAge}, baseSeed, coarseLevel, 1U});
    const bool backwardReplay = sought && direct && sameSecularState(*sought, *direct);

    NativeThreadPool workers{ThreadQualityOfService::PerformanceCore, 3};
    std::atomic<bool> validSlots{true};
    for (const std::uint32_t batch : {0U, 1U, 2U, 3U, 42U, 642U}) {
        for (int repeat = 0; repeat < 12; ++repeat) {
            std::array<std::atomic<int>, 642> visits{};
            std::array<std::atomic<int>, 4> active{};
            workers.executeParallelFor(batch, [&](std::uint32_t item, std::uint32_t slot) {
                if (item >= batch || slot >= active.size()) {
                    validSlots.store(false);
                    return;
                }
                if (active[slot].fetch_add(1) != 0) {
                    validSlots.store(false);
                }
                ++visits[item];
                --active[slot];
            });
            for (std::uint32_t item = 0; item < batch; ++item) {
                if (visits[item] != 1) {
                    validSlots.store(false);
                }
            }
        }
    }

    const bool cancelled = verifySupersededRequest();
    const bool seedReplay = verifySeededReplay();
    const bool secularPathIndependent = verifySecularWorkerPathIndependence();
    const bool deepEpochClockAuthority = verifyDeepEpochClockBoundaryAuthority();
    const bool snapshotIdentity = verifySurfaceCoolingSnapshotIdentity();
    const bool passed = seedReplay && checkpoints && usesCachedState && backwardReplay && validSlots && cancelled &&
                        secularPathIndependent && deepEpochClockAuthority && snapshotIdentity;
    std::printf("[surface-cooling-session] %s replay=%d cache=%d backward=%d worker slots=%d superseded=%d "
                "seed replay=%d secular path=%d deep clock=%d snapshot id=%d\n",
                passed ? "PASS" : "FAIL", checkpoints, usesCachedState, backwardReplay, validSlots.load(), cancelled,
                seedReplay, secularPathIndependent, deepEpochClockAuthority, snapshotIdentity);
    return passed;
}

} // namespace derivean::application::test
