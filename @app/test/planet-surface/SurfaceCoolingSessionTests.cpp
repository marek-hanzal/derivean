#include "GpuContractTests.hpp"

#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-clock/service/SurfaceCoolingWorker.hpp"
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

[[nodiscard]] bool sameThermalSample(const SurfaceCoolingReadings& first, const SurfaceCoolingReadings& second) {
    if (!first.planet || !second.planet ||
        first.planet->origin != second.planet->origin ||
        first.planet->lidBoundaryLoads != second.planet->lidBoundaryLoads ||
        first.planet->surfaceTemperaturesKelvin != second.planet->surfaceTemperaturesKelvin ||
        first.planet->radiatedEnergyJoules != second.planet->radiatedEnergyJoules ||
        first.planet->transferredHeatFromWarmRegionsJoules != second.planet->transferredHeatFromWarmRegionsJoules ||
        first.planet->lidDeformation != second.planet->lidDeformation ||
        first.planet->lidTransport != second.planet->lidTransport ||
        first.patch.centerLidBond.fractureAgeSeconds != second.patch.centerLidBond.fractureAgeSeconds) return false;
    for (std::size_t region = 0; region < first.planet->surfaceContraction.size(); ++region) {
        const auto& left = first.planet->surfaceContraction[region];
        const auto& right = second.planet->surfaceContraction[region];
        if (left.solidDepthMeters != right.solidDepthMeters ||
            left.volumeChangeCubicMetersPerSquareMeter != right.volumeChangeCubicMetersPerSquareMeter) return false;
    }
    for (std::size_t column = 0; column < first.patch.columns.size(); ++column) {
        if (first.patch.columns[column].surfaceTemperatureKelvin != second.patch.columns[column].surfaceTemperatureKelvin ||
            first.patch.columns[column].radiatedEnergyJoulesPerSquareMeter != second.patch.columns[column].radiatedEnergyJoulesPerSquareMeter) return false;
    }
    return true;
}

[[nodiscard]] bool verifySupersededRequest() {
    using simulation::postImpact::MantleConvection;
    using namespace std::chrono_literals;
    SurfaceCoolingWorker worker;
    worker.request({{1000000.0 * 365.25 * 86400.0}, MantleConvection::Disabled, true});
    std::this_thread::sleep_for(5ms);
    worker.discardPending();
    constexpr auto alternateSeed = simulation::postImpact::referenceImpactThermalSeed + 1U;
    // Rounding at the thermal kernel must preserve the exact clock on the worker reply.
    constexpr simulation::time::SimulationClock replacementClock{0.25, 1.0e-18};
    worker.request({replacementClock, MantleConvection::Enabled, true, alternateSeed});
    const auto timeout = std::chrono::steady_clock::now() + 5s;
    while (std::chrono::steady_clock::now() < timeout) {
        if (const auto snapshot = worker.takeReady()) {
            return simulation::time::areSimulationClocksEqual(snapshot->clock, replacementClock) &&
                snapshot->cooling && snapshot->cooling->planet &&
                snapshot->cooling->planet->origin.impactSeed == alternateSeed &&
                snapshot->cooling->planet->radiatedEnergyJoules > 0.0;
        }
        std::this_thread::sleep_for(1ms);
    }
    return false;
}

[[nodiscard]] bool verifySeededReplay() {
    using namespace simulation::postImpact;
    constexpr auto alternateSeed = referenceImpactThermalSeed + 1U;
    constexpr double oneDaySeconds = 86400.0;
    SurfaceCoolingSession session;
    const SurfaceCoolingRequest initialRequest{{0.0}, MantleConvection::Enabled, true, alternateSeed};
    const auto initial = sampleSurfaceCooling(session, initialRequest);
    const auto evolved = sampleSurfaceCooling(session, {{oneDaySeconds}, MantleConvection::Enabled, true, alternateSeed});
    const auto switched = sampleSurfaceCooling(session, {{oneDaySeconds}, MantleConvection::Enabled, true, referenceImpactThermalSeed});
    const auto direct = evaluateSurfaceCooling({{oneDaySeconds}, MantleConvection::Enabled, true, referenceImpactThermalSeed});
    const auto restored = sampleSurfaceCooling(session, initialRequest);
    return initial && evolved && switched && direct && restored && initial->planet && evolved->planet && switched->planet &&
        initial->planet->origin == evolved->planet->origin &&
        evolved->planet->surfaceTemperaturesKelvin != switched->planet->surfaceTemperaturesKelvin &&
        sameThermalSample(*switched, *direct) && sameThermalSample(*restored, *initial);
}

} // namespace

bool verifySurfaceCoolingSession() {
    using namespace engine::threading;
    using simulation::postImpact::MantleConvection;
    NativeThreadPool workers{ThreadQualityOfService::PerformanceCore, 3};
    const simulation::ParallelExecutor executor{&workers, workers.workerCount() + 1U,
        [](void* context, std::size_t count, simulation::ParallelExecutor::Task task, void* taskContext) {
            static_cast<NativeThreadPool*>(context)->executeParallelFor(static_cast<std::uint32_t>(count),
                [=](std::uint32_t item, std::uint32_t slot) { task(taskContext, item, slot); });
        }};
    constexpr double daySeconds = 86400.0;
    SurfaceCoolingSession session;
    bool checkpoints = true;
    for (const double ageSeconds : {daySeconds, 14.0 * daySeconds, 18.0 * daySeconds, 24.0 * daySeconds, 24.0 * daySeconds + 0.25}) {
        const auto current = sampleSurfaceCooling(session, {{ageSeconds}, MantleConvection::Disabled, true}, {}, executor);
        const auto replay = evaluateSurfaceCooling({{ageSeconds}, MantleConvection::Disabled, true});
        checkpoints &= current && replay && sameThermalSample(*current, *replay);
    }
    if (!session.planet || !session.planetReadings) return false;
    const auto before = session.planet->cursor.ageSeconds;
    std::size_t dispatched = 0U;
    const simulation::ParallelExecutor trackDispatch{&dispatched, 1U,
        [](void* context, std::size_t count, simulation::ParallelExecutor::Task task, void* taskContext) {
            ++*static_cast<std::size_t*>(context);
            for (std::size_t item = 0; item < count; ++item) task(taskContext, item, 0U);
        }};
    const auto toggled = sampleSurfaceCooling(session, {{24.0 * daySeconds + 0.25}, MantleConvection::Enabled, true}, {}, trackDispatch);
    const bool usesCachedPlanet = dispatched == 0U && toggled && toggled->planet && session.planet->cursor.ageSeconds == before &&
        toggled->planet->radiatedEnergyJoules == session.planetReadings->radiatedEnergyJoules;

    const double seekAge = 24.0 * daySeconds + 0.125;
    const auto sought = sampleSurfaceCooling(session, {{seekAge}, MantleConvection::Disabled, true}, {}, trackDispatch);
    const auto direct = evaluateSurfaceCooling({{seekAge}, MantleConvection::Disabled, true});
    const bool backwardReplay = sought && direct && dispatched > 1U && sameThermalSample(*sought, *direct);

    std::atomic<bool> validSlots{true};
    for (const std::uint32_t batch : {0U, 1U, 2U, 3U, 42U, 642U}) {
        for (int repeat = 0; repeat < 12; ++repeat) {
            std::array<std::atomic<int>, 642> visits{};
            std::array<std::atomic<int>, 4> active{};
            workers.executeParallelFor(batch, [&](std::uint32_t item, std::uint32_t slot) {
                if (item >= batch || slot >= active.size()) { validSlots.store(false); return; }
                if (active[slot].fetch_add(1) != 0) validSlots.store(false);
                ++visits[item];
                --active[slot];
            });
            for (std::uint32_t item = 0; item < batch; ++item) {
                if (visits[item] != 1) validSlots.store(false);
            }
        }
    }
    constexpr double thousandYearsSeconds = 1000.0 * 365.25 * daySeconds;
    const auto late = sampleSurfaceCooling(session, {{thousandYearsSeconds}, MantleConvection::Enabled, true}, {}, executor);
    const auto lateReplay = evaluateSurfaceCooling({{thousandYearsSeconds}, MantleConvection::Enabled, true});
    const bool loadedReplay = late && lateReplay && sameThermalSample(*late, *lateReplay) &&
        std::ranges::any_of(late->planet->lidBoundaryLoads, [](const auto& boundary) {
            return boundary.firstForcePerWidthNewtonsPerMeter != 0.0;
        });
    const auto fractured = sampleSurfaceCooling(session, {{100.0 * thousandYearsSeconds}, MantleConvection::Enabled, true}, {}, executor);
    const auto fracturedReplay = evaluateSurfaceCooling({{100.0 * thousandYearsSeconds}, MantleConvection::Enabled, true});
    const bool faultReplay = fractured && fracturedReplay && sameThermalSample(*fractured, *fracturedReplay) &&
        fractured->planet->lidDeformation && fractured->planet->lidDeformation->shear.contacts.front().bands.front().fractureAgeSeconds;
    const bool cancelled = verifySupersededRequest();
    const bool seedReplay = verifySeededReplay();
    const bool passed = seedReplay && checkpoints && usesCachedPlanet && backwardReplay && validSlots && cancelled && loadedReplay && faultReplay;
    std::printf("[surface-cooling-session] %s replay=%d cache=%d backward=%d worker slots=%d superseded=%d loaded lid replay=%d seed replay=%d fault replay=%d\n",
        passed ? "PASS" : "FAIL", checkpoints, usesCachedPlanet, backwardReplay, validSlots.load(), cancelled, loadedReplay,
        seedReplay, faultReplay);
    return passed;
}

} // namespace derivean::application::test
