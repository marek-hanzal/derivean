#pragma once

#include "game/type/Game.hpp"
#include "planet/type/GlobeMesh.hpp"
#include "runtime/service/CheckpointStore.hpp"
#include "planet/type/World.hpp"

#include <atomic>
#include <chrono>
#include <cstdint>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <thread>
#include <vector>

namespace derivean::app {

enum class LoaderPhase : uint8_t {
    Idle,
    Evolving,
    PausedOnGlobe,
    Landing,
};

struct LoadProgress {
    LoaderPhase phase{LoaderPhase::Idle};
    float fraction{};
    std::string stage{"Initializing"};
    double currentYears{};
    double targetYears{};
    double etaSeconds{-1.0};
    double surfaceKelvin{1800.0};
    double co2Bar{};
    double landPct{};
    double lithosphereKm{};
    bool hasOcean{};
    bool magmaOceanClosed{};
    size_t eventCount{};
    bool active{};
    bool stopRequested{};
    bool geologyHalted{};
    std::string geologyFailureReason;
    std::string statusNotice;
};

struct LiveGlobeUpdate {
    planet::GlobeMeshData mesh;
    std::shared_ptr<const planet::Planet> planet;
    bool fullDetail{};
};

// Orchestrates background geological evolution with live 3D globe preview streaming, versioned disk
// checkpoints, explicit Stop (pause on globe), Continue, and separate click-to-land / auto-land.
class WorldLoader {
public:
    struct LoadedWorld {
        std::unique_ptr<Game> game;
        planet::GlobeMeshData globeMesh;
        double loadMs{};
        uint64_t seed{};
        double ageYears{};
    };

    explicit WorldLoader(std::filesystem::path checkpointDir = {}, bool readDiskCache = true);
    ~WorldLoader();

    // Starts geological evolution for `(seed, ageYears)`. When `autoLand` is false, stops on the
    // interactive 3D globe (`PausedOnGlobe`) so the player chooses where to land; when `autoLand`
    // is true (CLI smoke/bench or quick in-game age step), lands automatically once `ageYears` is reached.
    // Set `forceReadDiskCache` when explicitly resuming a saved checkpoint from the startup menu.
    void start(uint64_t seed, double ageYears, bool autoLand = false, bool forceReadDiskCache = false);

    // Enumerates valid saved worlds on disk matching the production grid & physics version.
    [[nodiscard]] std::vector<SavedWorldInfo> listSavedWorlds() const { return store_.listSavedWorlds(); }

    // Locates the newest on-disk `.drvc` checkpoint path for `(seed, maxAgeYears)` for forensic handoff.
    [[nodiscard]] std::filesystem::path findNearestCheckpointPath(uint64_t seed, double maxAgeYears) const {
        return store_.findNearestPath(seed, maxAgeYears);
    }

    // Finishes the current committed geological step, publishes surface & full-detail globe mesh,
    // persists a disk checkpoint, and pauses in `PausedOnGlobe` without landing.
    void requestStop();

    // Resumes geological evolution from `PausedOnGlobe` toward the originally requested target age.
    void resumeEvolution();

    // Steps backward or forward from `PausedOnGlobe` by `deltaYears` and pauses again on the globe.
    void stepAge(double deltaYears);

    // Lands from `PausedOnGlobe` at an explicit unit ECEF direction (or automatic spawn if nullopt).
    bool landAt(std::optional<geometry::Vec3> landingDir);

    void cancel();
    void discard();
    std::optional<LiveGlobeUpdate> takeLiveGlobe();
    std::optional<LoadedWorld> takeIfReady();
    LoadProgress progress() const;
    LoaderPhase phase() const;
    void join();
    bool takeFailure();

private:
    struct Request {
        uint64_t seed{};
        double ageYears{};
        bool autoLand{};
        bool forceReadDiskCache{};
    };

    void launchEvolutionLocked(Request request, std::shared_ptr<const planet::Planet> resumeFrom);
    void launchLandingLocked(std::shared_ptr<const planet::Planet> planet,
                             planet::GlobeMeshData fullMesh,
                             std::optional<geometry::Vec3> landingDir);
    void rememberCheckpointLocked(std::shared_ptr<const planet::Planet> saved);

    CheckpointStore store_;
    bool readDiskCache_{true};
    mutable std::mutex mutex_;
    LoaderPhase phase_{LoaderPhase::Idle};
    std::optional<LoadedWorld> built_;
    std::optional<LiveGlobeUpdate> liveGlobe_;
    std::optional<Request> pending_;
    std::shared_ptr<const planet::Planet> pausedPlanet_;
    planet::GlobeMeshData pausedGlobeMesh_;
    double pausedTargetAge_{};
    double resumeTargetAge_{};
    uint64_t pausedSeed_{};
    LoadProgress progress_{};
    std::chrono::steady_clock::time_point lastProgressAt_{};
    std::atomic<bool> cancel_{false};
    std::atomic<bool> stopRequested_{false};
    std::atomic<bool> evoAbort_{false};
    bool loading_{};
    bool failed_{};
    bool discarded_{};
    std::thread worker_;
    std::vector<std::shared_ptr<const planet::Planet>> checkpoints_;
};

} // namespace derivean::app
