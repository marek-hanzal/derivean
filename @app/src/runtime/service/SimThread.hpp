#pragma once

#include "game/type/Command.hpp"
#include "game/type/Frame.hpp"
#include "game/type/Game.hpp"
#include "sphere/type/SphereWorld.hpp"

#include <condition_variable>
#include <memory>
#include <mutex>
#include <optional>
#include <thread>
#include <vector>

namespace derivean::app {

// Immutable per-frame snapshot handed from the simulation thread to UI/globe telemetry (zero data races).
struct GlobeUiSnapshot {
    std::shared_ptr<const derivean::planet::Planet> planet;
    std::vector<derivean::weather::StormCell> storms;
    std::vector<derivean::seismology::GeoEvent> activeEvents;
    std::vector<derivean::impacts::ImpactEvent> activeImpacts;
};

struct SimStepResult {
    std::unique_ptr<derivean::Frame> frame;
    GlobeUiSnapshot globe;
    std::optional<derivean::Inspection> inspection;
    bool flying{};
    derivean::geometry::Vec3 anchorUp{0.0, 0.0, 1.0};
};

// Dedicated high-priority simulation thread owning `derivean::Game` exclusively for 1-frame Sim/Render pipelining.
class SimThread {
public:
    SimThread() = default;
    ~SimThread();
    SimThread(const SimThread&) = delete;
    SimThread& operator=(const SimThread&) = delete;

    // Takes sole ownership of `game` and launches the dedicated simulation thread.
    void start(std::unique_ptr<derivean::Game> game);

    // Joins the simulation thread and destroys the owned `Game` cleanly.
    void stop();

    [[nodiscard]] bool active() const noexcept { return worker_.joinable(); }

    // Queues the next engine command; executes asynchronously while the main thread renders the previous frame.
    void submit(const derivean::Command& cmd, bool wantInspect = false);

    // Collects the completed step result (waits if the in-flight step is still running when `waitIfBusy` is true).
    [[nodiscard]] std::optional<SimStepResult> takeCompleted(bool waitIfBusy);

private:
    void loop();

    std::unique_ptr<derivean::Game> game_;
    std::thread worker_;
    std::mutex mu_;
    std::condition_variable cvWork_;
    std::condition_variable cvDone_;

    bool stopping_{false};
    bool hasPending_{false};
    bool busy_{false};
    bool pendingInspect_{false};
    derivean::Command pendingCmd_{};
    std::optional<SimStepResult> completed_;
};

} // namespace derivean::app
