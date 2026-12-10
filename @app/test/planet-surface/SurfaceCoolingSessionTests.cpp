#include "DeepEpochClockBoundaryChecks.hpp"
#include "GpuContractTests.hpp"
#include "SharedPlanetCoolingFixture.hpp"
#include "SurfaceCoolingSnapshotIdentityChecks.hpp"

#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-clock/service/SurfaceCoolingWorker.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "threading/service/NativeThreadPool.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <thread>

namespace derivean::application::test {

namespace {

[[nodiscard]] bool sameThermalSample(const simulation::postImpact::PostImpactPlanetCooling& first,
                                     const simulation::postImpact::PostImpactPlanetCooling& second) {
    if (first.origin != second.origin || first.lidBoundaryLoads != second.lidBoundaryLoads ||
        first.surfaceTemperaturesKelvin != second.surfaceTemperaturesKelvin ||
        first.radiatedEnergyJoules != second.radiatedEnergyJoules ||
        first.transferredHeatFromWarmRegionsJoules != second.transferredHeatFromWarmRegionsJoules ||
        first.lidDeformation != second.lidDeformation || first.lidTransport != second.lidTransport ||
        first.meltCooling != second.meltCooling) {
        return false;
    }
    for (std::size_t region = 0; region < first.surfaceContraction.size(); ++region) {
        const auto& left = first.surfaceContraction[region];
        const auto& right = second.surfaceContraction[region];
        if (left.solidDepthMeters != right.solidDepthMeters ||
            left.volumeChangeCubicMetersPerSquareMeter != right.volumeChangeCubicMetersPerSquareMeter) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifySupersededRequest() {
    using namespace std::chrono_literals;
    SurfaceCoolingWorker worker;
    worker.request({{1000000.0 * 365.25 * 86400.0}});
    std::this_thread::sleep_for(5ms);
    worker.discardPending();
    constexpr auto alternateSeed = simulation::postImpact::referenceImpactThermalSeed + 1U;
    // Rounding at the thermal kernel must preserve the exact clock on the worker reply.
    constexpr simulation::time::SimulationClock replacementClock{0.25, 1.0e-18};
    worker.request({replacementClock, alternateSeed});
    const auto timeout = std::chrono::steady_clock::now() + 5s;
    while (std::chrono::steady_clock::now() < timeout) {
        if (const auto snapshot = worker.takeReady()) {
            return simulation::time::areSimulationClocksEqual(snapshot->clock, replacementClock) && snapshot->cooling &&
                   snapshot->cooling->origin.impactSeed == alternateSeed &&
                   snapshot->cooling->radiatedEnergyJoules > 0.0;
        }
        std::this_thread::sleep_for(1ms);
    }
    return false;
}

[[nodiscard]] bool verifySecularWorkerPathIndependence() {
    using namespace std::chrono_literals;
    constexpr double yearSeconds = 365.25 * 86400.0;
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
    const auto sameSecular = [](const simulation::secularThermal::SecularThermalPlanetState& first,
                                const simulation::secularThermal::SecularThermalPlanetState& second) {
        if (first.elapsedSeconds != second.elapsedSeconds || first.cells.size() != second.cells.size() ||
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
    };

    const SurfaceCoolingRequest oneThousandYears{
        {1000.0 * yearSeconds},
        simulation::postImpact::referenceImpactThermalSeed,
        std::nullopt,
        true,
        simulation::sphere::coarsePostImpactSubdivisionLevel,
    };
    const SurfaceCoolingRequest fiveHundredYears{
        {500.0 * yearSeconds},
        simulation::postImpact::referenceImpactThermalSeed,
        std::nullopt,
        true,
        simulation::sphere::coarsePostImpactSubdivisionLevel,
    };

    const auto direct = waitForSnapshot(oneThousandYears);
    const auto midpoint = waitForSnapshot(fiveHundredYears);
    const auto viaMidpoint = waitForSnapshot(oneThousandYears);

    // Supersede a long 4.5 Gyr secular request mid-flight and confirm the replacement target matches identically.
    worker.request({
        {4.5e9 * yearSeconds},
        simulation::postImpact::referenceImpactThermalSeed,
        std::nullopt,
        true,
        simulation::sphere::coarsePostImpactSubdivisionLevel,
    });
    std::this_thread::sleep_for(2ms);
    const auto afterCancel = waitForSnapshot(oneThousandYears);

    return direct && direct->cooling && direct->secularThermal && midpoint && midpoint->cooling &&
           midpoint->secularThermal && viaMidpoint && viaMidpoint->cooling && viaMidpoint->secularThermal &&
           afterCancel && afterCancel->cooling && afterCancel->secularThermal &&
           sameSecular(*direct->secularThermal, *viaMidpoint->secularThermal) &&
           sameSecular(*direct->secularThermal, *afterCancel->secularThermal);
}

[[nodiscard]] bool verifySeededReplay() {
    using namespace simulation::postImpact;
    constexpr auto alternateSeed = referenceImpactThermalSeed + 1U;
    constexpr double oneDaySeconds = 86400.0;
    SurfaceCoolingSession session;
    const SurfaceCoolingRequest initialRequest{{0.0}, alternateSeed};
    const auto executor = sharedTestParallelExecutor();
    const auto initial = sampleSurfaceCooling(session, initialRequest, {}, executor);
    const auto evolved = sampleSurfaceCooling(session, {{oneDaySeconds}, alternateSeed}, {}, executor);
    const auto switched = sampleSurfaceCooling(session, {{oneDaySeconds}, referenceImpactThermalSeed}, {}, executor);
    const auto direct = evaluateSurfaceCoolingParallel({{oneDaySeconds}, referenceImpactThermalSeed});
    const auto restored = sampleSurfaceCooling(session, initialRequest, {}, executor);
    return initial && evolved && switched && direct && restored && initial->origin == evolved->origin &&
           evolved->surfaceTemperaturesKelvin != switched->surfaceTemperaturesKelvin &&
           sameThermalSample(*switched, *direct) && sameThermalSample(*restored, *initial);
}

} // namespace

bool verifySurfaceCoolingSession() {
    using namespace engine::threading;
    NativeThreadPool workers{ThreadQualityOfService::PerformanceCore, 3};
    const simulation::ParallelExecutor executor = sharedTestParallelExecutor();
    constexpr double daySeconds = 86400.0;
    SurfaceCoolingSession session;
    bool checkpoints = true;
    for (const double ageSeconds :
         {daySeconds, 14.0 * daySeconds, 18.0 * daySeconds, 24.0 * daySeconds, 24.0 * daySeconds + 0.25}) {
        const auto current = sampleSurfaceCooling(session, {{ageSeconds}}, {}, executor);
        const auto replay = evaluateSurfaceCoolingParallel({{ageSeconds}});
        checkpoints &= current && replay && sameThermalSample(*current, *replay);
    }
    if (!session.planet || !session.readings) {
        return false;
    }
    const auto before = session.planet->cursor.ageSeconds;
    std::size_t dispatched = 0U;
    const simulation::ParallelExecutor trackDispatch{
        &dispatched, 1U,
        [](void* context, std::size_t count, simulation::ParallelExecutor::Task task, void* taskContext) {
            ++*static_cast<std::size_t*>(context);
            for (std::size_t item = 0; item < count; ++item) {
                task(taskContext, item, 0U);
            }
        }};
    const auto cached = sampleSurfaceCooling(session, {{24.0 * daySeconds + 0.25}}, {}, trackDispatch);
    const bool usesCachedPlanet = dispatched == 0U && cached && session.planet->cursor.ageSeconds == before &&
                                  cached->radiatedEnergyJoules == session.readings->radiatedEnergyJoules;

    const double seekAge = 24.0 * daySeconds + 0.125;
    const auto sought = sampleSurfaceCooling(session, {{seekAge}}, {}, trackDispatch);
    const auto direct = evaluateSurfaceCoolingParallel({{seekAge}});
    const bool backwardReplay = sought && direct && dispatched > 1U && sameThermalSample(*sought, *direct);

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
    constexpr double thousandYearsSeconds = 1000.0 * 365.25 * daySeconds;
    const auto late = sampleSurfaceCooling(session, {{thousandYearsSeconds}}, {}, executor);
    const bool loadedLid = late && std::ranges::any_of(late->lidBoundaryLoads, [](const auto& boundary) {
                               return boundary.firstForcePerWidthNewtonsPerMeter != 0.0;
                           });
    const auto fractured = sampleSurfaceCooling(session, {{100.0 * thousandYearsSeconds}}, {}, executor);
    const auto& fracturedReplay = sharedHundredThousandYearCooling();
    const bool faultReplay = fractured && fracturedReplay && sameThermalSample(*fractured, *fracturedReplay) &&
                             fractured->lidDeformation &&
                             fractured->lidDeformation->shear.contacts.front().bands.front().fractureAgeSeconds;
    const bool cancelled = verifySupersededRequest();
    const bool seedReplay = verifySeededReplay();
    const bool secularPathIndependent = verifySecularWorkerPathIndependence();
    const bool deepEpochClockAuthority = verifyDeepEpochClockBoundaryAuthority(executor);
    const bool snapshotIdentity = verifySurfaceCoolingSnapshotIdentity(executor);
    const bool passed = seedReplay && checkpoints && usesCachedPlanet && backwardReplay && validSlots && cancelled &&
                        loadedLid && faultReplay && secularPathIndependent && deepEpochClockAuthority &&
                        snapshotIdentity;
    std::printf("[surface-cooling-session] %s replay=%d cache=%d backward=%d worker slots=%d superseded=%d loaded "
                "lid=%d seed replay=%d fault replay=%d secular path=%d deep clock=%d snapshot id=%d\n",
                passed ? "PASS" : "FAIL", checkpoints, usesCachedPlanet, backwardReplay, validSlots.load(), cancelled,
                loadedLid, seedReplay, faultReplay, secularPathIndependent, deepEpochClockAuthority, snapshotIdentity);
    return passed;
}

} // namespace derivean::application::test
