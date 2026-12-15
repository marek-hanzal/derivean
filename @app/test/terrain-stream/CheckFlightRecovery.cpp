#include "terrain-stream/CheckFlightRecovery.hpp"
#include "terrain-stream/CheckFlightLight.hpp"
#include <atomic>
#include <chrono>
#include <numbers>
#include <thread>

namespace derivean::application::test {
void checkFlightRecovery(const LocalTerrainControl::Snapshot& first, const LocalTerrainControl::Snapshot& second,
                         const LocalTerrainControl::Snapshot& third) {
    using namespace std::chrono_literals;
    using engine::test::require;
    constexpr SDL_Rect viewport{0, 0, 1440, 900};
    const engine::camera::FlightState camera{{256, 0, 1024}, {1, 0, 0}, {0, 0, 1}, -std::numbers::pi / 2};
    // This distant view has one exterior publication per snapshot and no native or page work to trigger another
    // attempt.
    std::atomic<unsigned> attempts = 0;
    LocalTerrainControl terrain([&](const auto&... arguments) -> decltype(render::prepareFlightTerrain(arguments...)) {
        const auto attempt = ++attempts;
        if (attempt == 1) {
            return std::unexpected("temporary packing failure");
        }
        if (attempt == 3 || attempt == 4) {
            throw std::runtime_error("persistent packing failure");
        }
        return render::prepareFlightTerrain(arguments...);
    });
    terrain.enter({{0, 0, 1}, {0, 0, 1}, {}}, viewport, true).value();
    const auto update = [&](const LocalTerrainControl::Snapshot& snapshot) {
        terrain.update(snapshot, viewport, camera);
        const auto frame = terrain.frame();
        require(frame && frame->flight && !frame->appearance && !frame->terrain &&
                    frame->requestedRevision == engine::planetRun::describeRevision(*snapshot).revision,
                "failed flight preparation invented a native window or lost its requested revision");
        return frame;
    };
    const auto await = [&](const LocalTerrainControl::Snapshot& snapshot, LocalTerrainPhase phase) {
        const auto deadline = std::chrono::steady_clock::now() + 30s;
        for (;;) {
            auto frame = update(snapshot);
            if (frame->phase == phase) {
                return frame;
            }
            require(std::chrono::steady_clock::now() < deadline, "timed out waiting for recovery of flight appearance");
            std::this_thread::sleep_for(1ms);
        }
    };
    const auto pending = update(first);
    require(pending->phase == LocalTerrainPhase::pending && !pending->flightTerrain && pending->error.empty(),
            "a newly requested flight must start pending");
    const auto failed = await(first, LocalTerrainPhase::failed);
    require(failed->error == "temporary packing failure" && !failed->flightTerrain && !failed->flightSurface,
            "a failed initial appearance must publish the error without synthetic fallback geometry");
    const auto restored = await(first, LocalTerrainPhase::ready);
    require(attempts == 2, "the failed first appearance did not retry on the same paused request");
    require(restored->flightTerrain && !restored->flightTerrain->regions.empty() && restored->error.empty(),
            "retry did not publish the real distant terrain");
    checkFlightLight(*restored);
    const auto retained = await(second, LocalTerrainPhase::failed);
    require(retained->error == "persistent packing failure" && retained->snapshot == first &&
                retained->flightTerrain == restored->flightTerrain && retained->flight == restored->flight,
            "a failed subsequent appearance did not preserve the complete prior image");
    checkFlightLight(*retained);
    const auto deadline = std::chrono::steady_clock::now() + 30s;
    while (attempts < 4) {
        require(std::chrono::steady_clock::now() < deadline && update(second) == retained,
                "retry failed to retain the preceding snapshot");
        std::this_thread::sleep_for(1ms);
    }
    for (unsigned tick = 0; tick < 50; ++tick) {
        require(update(second) == retained, "a persistent error changed the last complete image");
        std::this_thread::sleep_for(1ms);
    }
    require(attempts == 4, "a persistent failure retried without a bound");
    const auto next = await(third, LocalTerrainPhase::ready);
    require(attempts == 5 && next->snapshot == third && next->flightTerrain != restored->flightTerrain &&
                next->error.empty(),
            "a fresh committed request did not recover from persistent failure");
    checkFlightLight(*next);
}
} // namespace derivean::application::test
