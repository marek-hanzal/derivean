// Cohesive background world evolution, live 3D globe preview streaming, disk checkpointing, and landing orchestrator (652 lines).
#include "runtime/service/WorldLoader.hpp"

#include "core/service/Workers.hpp"
#include "planet/fn/GlobeMesh.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "runtime/fn/CheckpointCadence.hpp"
#include "threads/type/Threads.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <numbers>
#include <utility>

namespace derivean::app {
namespace {

// Target ~5 Hz (200 ms) mid-evolution live globe preview cadence (4-6 Hz band).
constexpr double kLiveGlobeIntervalSec = 0.20;

bool isCheckpointCacheDisabledByEnv() {
    const char* val = std::getenv("DERIVEAN_DISABLE_CHECKPOINT_CACHE");
    if (!val || val[0] == '\0') return false;
    return std::strcmp(val, "0") != 0
        && std::strcmp(val, "false") != 0
        && std::strcmp(val, "FALSE") != 0;
}

void applyTelemetry(LoadProgress& out, const planet::PlanetSummary& s) {
    out.surfaceKelvin = s.surfaceKelvin;
    out.co2Bar = s.co2Bar;
    out.landPct = 100.0 * s.landFraction;
    out.lithosphereKm = s.lithosphereKm;
    out.hasOcean = s.hasOcean;
    out.magmaOceanClosed = s.magmaOceanClosed;
    out.eventCount = s.eventCount;
}

void populateTelemetry(LoadProgress& out, const planet::Planet& planet) {
    applyTelemetry(out, planet::summarizePlanet(planet));
}

std::string formatNoticeAge(double years) {
    char buf[48];
    if (years >= 1.0e9) std::snprintf(buf, sizeof(buf), "%.2f Gyr", years * 1.0e-9);
    else if (years >= 1.0e6) std::snprintf(buf, sizeof(buf), "%.1f Myr", years * 1.0e-6);
    else if (years >= 1.0e3) std::snprintf(buf, sizeof(buf), "%.1f kyr", years * 1.0e-3);
    else std::snprintf(buf, sizeof(buf), "%.0f yr", std::max(0.0, years));
    return buf;
}

} // namespace

WorldLoader::WorldLoader(std::filesystem::path checkpointDir, bool readDiskCache)
    : store_(std::move(checkpointDir)), readDiskCache_(readDiskCache) {}

WorldLoader::~WorldLoader() {
    cancel();
    join();
}

void WorldLoader::cancel() {
    cancel_.store(true, std::memory_order_relaxed);
    evoAbort_.store(true, std::memory_order_relaxed);
    std::lock_guard lock(mutex_);
    pending_.reset();
    discarded_ = true;
}

void WorldLoader::join() {
    if (worker_.joinable()) worker_.join();
}

void WorldLoader::rememberCheckpointLocked(std::shared_ptr<const planet::Planet> saved) {
    if (!saved) return;
    const planet::PlanetSummary savedSum = planet::planetMeta(*saved);
    std::erase_if(checkpoints_, [&](const auto& p) {
        const planet::PlanetSummary ps = planet::planetMeta(*p);
        return ps.seed == savedSum.seed && ps.ageYears == savedSum.ageYears;
    });
    checkpoints_.push_back(std::move(saved));
    constexpr size_t maxCheckpoints = 8;
    if (checkpoints_.size() > maxCheckpoints) checkpoints_.erase(checkpoints_.begin());
}

void WorldLoader::launchEvolutionLocked(Request request, std::shared_ptr<const planet::Planet> resumeFrom) {
    join();
    auto isUsableCheckpoint = [&](const std::shared_ptr<const planet::Planet>& p) {
        if (!p || !planet::matchesProductionProfile(*p)) return false;
        const planet::PlanetSummary s = planet::planetMeta(*p);
        return s.seed == request.seed && s.ageYears <= request.ageYears;
    };
    std::shared_ptr<const planet::Planet> ramCheckpoint = isUsableCheckpoint(resumeFrom) ? std::move(resumeFrom) : nullptr;
    if (!ramCheckpoint) {
        double bestAge = -1.0;
        for (const auto& saved : checkpoints_) {
            if (isUsableCheckpoint(saved)) {
                const double age = planet::planetMeta(*saved).ageYears;
                if (!ramCheckpoint || age > bestAge) {
                    ramCheckpoint = saved;
                    bestAge = age;
                }
            }
        }
    }

    built_.reset();
    liveGlobe_.reset();
    pausedPlanet_.reset();
    pausedGlobeMesh_ = {};
    pausedSeed_ = request.seed;
    pausedTargetAge_ = request.ageYears;
    phase_ = LoaderPhase::Evolving;
    loading_ = true;
    failed_ = false;
    discarded_ = false;
    cancel_.store(false, std::memory_order_relaxed);
    stopRequested_.store(false, std::memory_order_relaxed);
    evoAbort_.store(false, std::memory_order_relaxed);

    const double initialStart = ramCheckpoint ? planet::planetMeta(*ramCheckpoint).ageYears : 0.0;
    progress_ = {};
    progress_.phase = LoaderPhase::Evolving;
    progress_.stage = ramCheckpoint ? "Resuming from checkpoint" : "Initializing spherical mesh";
    progress_.currentYears = initialStart;
    progress_.targetYears = request.ageYears;
    progress_.etaSeconds = -1.0;
    progress_.active = true;
    if (ramCheckpoint) populateTelemetry(progress_, *ramCheckpoint);
    lastProgressAt_ = std::chrono::steady_clock::now();

    worker_ = std::thread([this, request, ramCheckpoint = std::move(ramCheckpoint), initialStart]() mutable {
        nameCallingThread("derivean-load");
        const auto start = std::chrono::steady_clock::now();
        auto prevAt = start;
        double prevRunFrac = 0.0;
        double emaRate = 0.0;
        double startYears = initialStart;

        auto publishProgress = [&](LoaderPhase ph, float frac, const char* stage, double currentYears,
                                   double targetYears, const planet::Planet* planet) {
            const auto now = std::chrono::steady_clock::now();
            const float clamped = std::clamp(frac, 0.0f, 1.0f);
            const double elapsed = std::chrono::duration<double>(now - start).count();
            const double span = targetYears - startYears;
            const double runFrac = span > 0.0 ? std::clamp((currentYears - startYears) / span, 0.0, 1.0) : 1.0;
            const double dt = std::chrono::duration<double>(now - prevAt).count();
            const double df = runFrac - prevRunFrac;
            if (df > 1e-5 && dt > 0.05) {
                const double instRate = df / dt;
                emaRate = emaRate > 0.0 ? (0.82 * emaRate + 0.18 * instRate) : instRate;
                prevAt = now;
                prevRunFrac = runFrac;
            }
            double eta = -1.0;
            const double progressedYears = currentYears - startYears;
            const bool pastWarmup = progressedYears >= 0.5e6 || runFrac >= 0.05;
            if (ph == LoaderPhase::Evolving && pastWarmup && elapsed >= 1.0 && runFrac > 1e-4 && runFrac < 0.999) {
                const double avgRate = runFrac / elapsed;
                const double rate = emaRate > 0.0 ? (0.65 * emaRate + 0.35 * avgRate) : avgRate;
                if (rate > 1e-6) eta = std::max(0.0, (1.0 - runFrac) / rate);
            }
            const std::optional<planet::PlanetSummary> summary = planet
                ? std::optional{planet::summarizePlanet(*planet)}
                : std::nullopt;
            std::lock_guard lock(mutex_);
            progress_.phase = ph;
            progress_.fraction = clamped;
            progress_.stage = stage ? stage : "";
            progress_.currentYears = currentYears;
            progress_.targetYears = targetYears;
            progress_.etaSeconds = eta;
            progress_.active = (ph == LoaderPhase::Evolving || ph == LoaderPhase::Landing);
            progress_.stopRequested = stopRequested_.load(std::memory_order_relaxed);
            if (summary) applyTelemetry(progress_, *summary);
            lastProgressAt_ = now;
        };

        auto publishGlobe = [&](const planet::Planet& pl, core::Workers* pool, bool fullDetail) {
            planet::GlobeMeshData mesh = fullDetail
                ? planet::buildGlobeMesh(pl, pool, /*subdivide=*/true)
                : planet::buildPreviewGlobeMesh(pl, pool);
            auto snap = fullDetail
                ? std::make_shared<const planet::Planet>(pl)
                : planet::makeGlobePreviewSnapshot(pl);
            // Latest-only preview slot: overwrite any unconsumed preview and drop it outside the lock
            // so the UI render loop never stalls on heap teardown under `mutex_`.
            std::optional<LiveGlobeUpdate> dropped;
            {
                std::lock_guard lock(mutex_);
                if (!discarded_ && !cancel_.load(std::memory_order_relaxed)) {
                    dropped = std::exchange(liveGlobe_, LiveGlobeUpdate{std::move(mesh), std::move(snap), fullDetail});
                }
            }
        };

        std::optional<LoadedWorld> builtWorld;
        std::shared_ptr<const planet::Planet> finalPlanet;
        planet::GlobeMeshData finalMesh;
        bool stopped = false;

        try {
            // Match coordinator thread QoS to Interactive pool workers so tid=0 stays on P-cores.
            core::Workers::setCurrentThreadHints(core::WorkerQos::Interactive, "derivean-ldr");
            // Workers participates on the calling thread; during interactive live-globe evolution (!autoLand)
            // reserve P-core headroom for main/UI/Metal/Audio to avoid P-core oversubscription.
            const unsigned threads = backgroundThreads();
            const unsigned reserve = (!request.autoLand && threads >= 8) ? 2u
                : ((!request.autoLand && threads >= 4) ? 1u : 0u);
            const unsigned workerThreads = threads > (1u + reserve) ? (threads - 1u - reserve) : 0u;
            core::Workers pool(workerThreads, core::WorkerQos::Interactive, "derivean-evo");

            // Check on-disk checkpoint store only when disk cache reads are enabled and strictly newer than
            // `ramCheckpoint` (header-only filter skips ~400 ms disk decompression when RAM is already ahead).
            const bool cacheDisabledByEnv = isCheckpointCacheDisabledByEnv();
            std::shared_ptr<const planet::Planet> diskCheckpoint;
            if ((readDiskCache_ || request.forceReadDiskCache) && !cacheDisabledByEnv) {
                const double minDiskAge = ramCheckpoint ? planet::planetMeta(*ramCheckpoint).ageYears : -1.0;
                diskCheckpoint = store_.loadNearest(request.seed, request.ageYears, &pool, minDiskAge);
            } else if (cacheDisabledByEnv) {
                std::fprintf(stderr,
                             "[checkpoint] Disk checkpoint cache bypassed (DERIVEAN_DISABLE_CHECKPOINT_CACHE); computing from t = 0\n");
            }
            std::shared_ptr<const planet::Planet> checkpoint = ramCheckpoint;
            if (diskCheckpoint && planet::matchesProductionProfile(*diskCheckpoint)) {
                const planet::PlanetSummary diskSum = planet::planetMeta(*diskCheckpoint);
                const double curAge = checkpoint ? planet::planetMeta(*checkpoint).ageYears : -1.0;
                if (diskSum.seed == request.seed && diskSum.ageYears <= request.ageYears
                    && (!checkpoint || diskSum.ageYears > curAge)) {
                    checkpoint = diskCheckpoint;
                }
            }
            startYears = checkpoint ? planet::planetMeta(*checkpoint).ageYears : 0.0;
            if (request.forceReadDiskCache && request.ageYears > 0.0) {
                std::string notice;
                if (!checkpoint) {
                    notice = "Saved checkpoint unavailable; restarting from 0 yr toward "
                        + formatNoticeAge(request.ageYears);
                } else if (startYears + 1.0 < request.ageYears) {
                    notice = "Resumed from earlier valid checkpoint at " + formatNoticeAge(startYears)
                        + " (requested " + formatNoticeAge(request.ageYears) + ")";
                }
                if (!notice.empty()) {
                    std::fprintf(stderr, "[loader] %s\n", notice.c_str());
                    std::lock_guard lock(mutex_);
                    progress_.statusNotice = std::move(notice);
                }
            }

            planet::Planet planet;
            bool surfacePublished = false;
            if (checkpoint) {
                planet = *checkpoint;
            } else {
                planet = planet::evolveStandardPlanet(request.seed, 0.0, &pool, {}, &evoAbort_);
                surfacePublished = !evoAbort_.load(std::memory_order_relaxed);
            }

            if (!cancel_.load(std::memory_order_relaxed)) {
                planet::PlanetSummary curSum = planet::planetMeta(planet);
                // Stream initial globe preview immediately for interactive globe sessions (never overwrite active world during autoLand seeks).
                publishProgress(LoaderPhase::Evolving,
                                request.ageYears > 0.0 ? float(std::clamp(curSum.ageYears / request.ageYears, 0.0, 1.0)) : 1.0f,
                                curSum.stageLabel, curSum.ageYears, request.ageYears, &planet);
                if (!request.autoLand) {
                    publishGlobe(planet, &pool, /*fullDetail=*/false);
                }

                auto lastMeshAt = std::chrono::steady_clock::now();
                double lastSavedAge = curSum.ageYears;

                if (curSum.ageYears < request.ageYears && !evoAbort_.load(std::memory_order_relaxed)) {
                    const planet::EvolutionProgressCallback evoCb = [&](const planet::EvolutionProgress& p) {
                        const double absRatio = p.targetYears > 0.0
                            ? std::clamp(p.currentYears / p.targetYears, 0.0, 1.0)
                            : 1.0;
                        const float frac = request.autoLand ? float(0.02 + 0.86 * absRatio) : float(absRatio);
                        const char* stage = p.planet ? planet::planetMeta(*p.planet).stageLabel : "Plate tectonics";
                        if (stopRequested_.load(std::memory_order_relaxed)) stage = "Finishing current step...";
                        publishProgress(LoaderPhase::Evolving, frac, stage, p.currentYears, p.targetYears, p.planet);

                        if (p.planet && !evoAbort_.load(std::memory_order_relaxed)) {
                            if (!request.autoLand) {
                                const auto now = std::chrono::steady_clock::now();
                                if (std::chrono::duration<double>(now - lastMeshAt).count() >= kLiveGlobeIntervalSec) {
                                    publishGlobe(*p.planet, &pool, /*fullDetail=*/false);
                                    lastMeshAt = std::chrono::steady_clock::now();
                                }
                            }
                            const double stepAge = p.currentYears;
                            if (!cacheDisabledByEnv
                                && shouldSaveCheckpointAt(stepAge, lastSavedAge, request.ageYears)) {
                                store_.save(*p.planet);
                                lastSavedAge = stepAge;
                            }
                        }
                    };
                    planet = planet::seekPlanet(planet, request.ageYears, &pool, evoCb, &evoAbort_);
                    surfacePublished = !evoAbort_.load(std::memory_order_relaxed);
                    curSum = planet::planetMeta(planet);
                } else if (curSum.ageYears >= request.ageYears) {
                    // Exact cache hit on committed checkpoint time: clear any stale pendingYears from an earlier target.
                    planet::resetPlanetPendingYears(planet);
                    planet::syncPlanetRotationClock(planet);
                    if (planet::hasPublishedSurface(planet)) surfacePublished = true;
                    curSum = planet::planetMeta(planet);
                }

                if (!cancel_.load(std::memory_order_relaxed)) {
                    stopped = stopRequested_.load(std::memory_order_relaxed);
                    if (stopped || !surfacePublished) {
                        if (stopped) planet::resetPlanetPendingYears(planet);
                        curSum = planet::planetMeta(planet);
                        publishProgress(LoaderPhase::Evolving,
                                        request.ageYears > 0.0 ? float(std::clamp(curSum.ageYears / request.ageYears, 0.0, 1.0)) : 1.0f,
                                        "Finalizing planetary surface", curSum.ageYears, request.ageYears, &planet);
                        planet::syncPlanetRotationClock(planet);
                        planet::publishPlanetSurface(planet, &pool);
                        curSum = planet::planetMeta(planet);
                    }

                    if (!cacheDisabledByEnv && curSum.ageYears > 0.0) {
                        store_.save(planet);
                    }

                    publishProgress(LoaderPhase::Evolving,
                                    request.autoLand ? 0.88f
                                                     : (request.ageYears > 0.0 ? float(std::clamp(curSum.ageYears / request.ageYears, 0.0, 1.0)) : 1.0f),
                                    "Building high-detail globe", curSum.ageYears, request.ageYears, &planet);
                    finalMesh = planet::buildGlobeMesh(planet, &pool, /*fullDetail=*/true);
                    finalPlanet = std::make_shared<const planet::Planet>(std::move(planet));

                    const bool geologyHalted = !curSum.lastGeologyStatus.committed
                        && curSum.lastGeologyStatus.reason != planet::GeologyFailureReason::Cancelled;
                    if (geologyHalted) {
                        std::fprintf(stderr, "[loader] Geology halted at %.2f Myr: %s\n",
                                     curSum.ageYears / 1.0e6,
                                     planet::geologyFailureReasonLabel(curSum.lastGeologyStatus.reason));
                    }
                    if (!request.autoLand || stopped || geologyHalted) {
                        LiveGlobeUpdate fullUpdate{finalMesh, finalPlanet, /*fullDetail=*/true};
                        std::optional<LiveGlobeUpdate> dropped;
                        {
                            std::lock_guard lock(mutex_);
                            if (!discarded_ && !cancel_.load(std::memory_order_relaxed)) {
                                dropped = std::exchange(liveGlobe_, std::move(fullUpdate));
                            }
                        }
                    }

                    if (request.autoLand && !stopped && !geologyHalted && !cancel_.load(std::memory_order_relaxed)) {
                        const planet::PlanetSummary fSum = planet::planetMeta(*finalPlanet);
                        const double effectiveAge = fSum.ageYears + fSum.pendingYears;
                        PlanetOptions options{};
                        options.seed = fSum.seed;
                        options.age = effectiveAge;
                        options.checkpointPublished = true;
                        auto game = std::make_unique<Game>(
                            options, finalPlanet.get(),
                            [&](const NatureProgress& p) {
                                publishProgress(LoaderPhase::Landing, p.fraction, p.stage,
                                                effectiveAge, request.ageYears, finalPlanet.get());
                            },
                            &cancel_);
                        if (!cancel_.load(std::memory_order_relaxed)) {
                            const double ms = std::chrono::duration<double, std::milli>(
                                std::chrono::steady_clock::now() - start).count();
                            builtWorld = LoadedWorld{std::move(game), finalMesh, ms, fSum.seed, effectiveAge};
                        }
                    }
                }
            }
        } catch (const std::exception& err) {
            std::fprintf(stderr, "[loader] Planet evolution failed: %s\n", err.what());
        } catch (...) {
            std::fprintf(stderr, "[loader] Planet evolution failed with unknown exception\n");
        }

        const std::optional<planet::PlanetSummary> finalSummary = finalPlanet
            ? std::optional{planet::summarizePlanet(*finalPlanet)}
            : std::nullopt;
        std::lock_guard lock(mutex_);
        const bool wasCancelled = cancel_.load(std::memory_order_relaxed);
        if (builtWorld && !wasCancelled) {
            rememberCheckpointLocked(finalPlanet);
            if (!discarded_) built_ = std::move(builtWorld);
            phase_ = LoaderPhase::Idle;
            progress_.phase = LoaderPhase::Idle;
            progress_.fraction = 1.0f;
            progress_.stage = "Ready";
            progress_.etaSeconds = 0.0;
            progress_.active = false;
            progress_.stopRequested = false;
        } else if (finalPlanet && !wasCancelled && !discarded_) {
            const planet::PlanetSummary& fSum = *finalSummary;
            rememberCheckpointLocked(finalPlanet);
            pausedPlanet_ = finalPlanet;
            pausedGlobeMesh_ = std::move(finalMesh);
            pausedSeed_ = fSum.seed;
            pausedTargetAge_ = request.ageYears;
            if (resumeTargetAge_ < request.ageYears) resumeTargetAge_ = request.ageYears;
            phase_ = LoaderPhase::PausedOnGlobe;
            progress_.phase = LoaderPhase::PausedOnGlobe;
            const double effectiveAge = fSum.ageYears + fSum.pendingYears;
            const double displayTarget = std::max(request.ageYears, resumeTargetAge_);
            progress_.fraction = displayTarget > 0.0
                ? float(std::clamp(effectiveAge / displayTarget, 0.0, 1.0))
                : 1.0f;
            progress_.currentYears = effectiveAge;
            progress_.targetYears = displayTarget;
            const bool geologyHalted = !fSum.lastGeologyStatus.committed
                && fSum.lastGeologyStatus.reason != planet::GeologyFailureReason::Cancelled;
            progress_.geologyHalted = geologyHalted;
            progress_.geologyFailureReason = geologyHalted
                ? planet::geologyFailureReasonLabel(fSum.lastGeologyStatus.reason)
                : "";
            progress_.stage = geologyHalted
                ? ("Geology halted: " + progress_.geologyFailureReason)
                : (stopped ? "Paused on globe" : "Ready to land");
            progress_.etaSeconds = 0.0;
            progress_.active = false;
            progress_.stopRequested = false;
            applyTelemetry(progress_, fSum);
        } else {
            failed_ = !discarded_ && !wasCancelled;
            phase_ = LoaderPhase::Idle;
            progress_.phase = LoaderPhase::Idle;
            progress_.active = false;
            progress_.stopRequested = false;
        }
        loading_ = false;
    });
}

void WorldLoader::launchLandingLocked(std::shared_ptr<const planet::Planet> planet,
                                      planet::GlobeMeshData fullMesh,
                                      std::optional<geometry::Vec3> landingDir) {
    join();
    built_.reset();
    phase_ = LoaderPhase::Landing;
    loading_ = true;
    failed_ = false;
    discarded_ = false;
    cancel_.store(false, std::memory_order_relaxed);
    stopRequested_.store(false, std::memory_order_relaxed);
    evoAbort_.store(false, std::memory_order_relaxed);

    const planet::PlanetSummary pSum = planet::planetMeta(*planet);
    const double effectiveAge = pSum.ageYears + pSum.pendingYears;
    progress_.phase = LoaderPhase::Landing;
    progress_.fraction = 0.15f;
    progress_.stage = "Atmosphere & ocean spin-up";
    progress_.currentYears = effectiveAge;
    progress_.targetYears = effectiveAge;
    progress_.etaSeconds = -1.0;
    progress_.active = true;
    progress_.stopRequested = false;
    progress_.geologyHalted = false;
    progress_.geologyFailureReason.clear();
    progress_.statusNotice.clear();
    populateTelemetry(progress_, *planet);
    lastProgressAt_ = std::chrono::steady_clock::now();

    worker_ = std::thread([this, planet = std::move(planet), fullMesh = std::move(fullMesh), landingDir, effectiveAge, seed = pSum.seed]() mutable {
        nameCallingThread("derivean-land");
        const auto start = std::chrono::steady_clock::now();
        std::optional<LoadedWorld> builtWorld;
        try {
            PlanetOptions options{};
            options.seed = seed;
            options.age = effectiveAge;
            options.landingSphere = landingDir;
            options.checkpointPublished = true;
            auto game = std::make_unique<Game>(
                options, planet.get(),
                [&](const NatureProgress& p) {
                    std::lock_guard lock(mutex_);
                    progress_.phase = LoaderPhase::Landing;
                    progress_.fraction = std::clamp(p.fraction, 0.0f, 1.0f);
                    progress_.stage = p.stage ? p.stage : "Landing";
                    progress_.currentYears = effectiveAge;
                    progress_.targetYears = effectiveAge;
                    progress_.active = true;
                    lastProgressAt_ = std::chrono::steady_clock::now();
                },
                &cancel_);
            if (!cancel_.load(std::memory_order_relaxed)) {
                const double ms = std::chrono::duration<double, std::milli>(
                    std::chrono::steady_clock::now() - start).count();
                builtWorld = LoadedWorld{std::move(game), std::move(fullMesh), ms, seed, effectiveAge};
            }
        } catch (const std::exception& err) {
            std::fprintf(stderr, "[loader] Planet landing failed: %s\n", err.what());
        } catch (...) {
            std::fprintf(stderr, "[loader] Planet landing failed with unknown exception\n");
        }

        std::lock_guard lock(mutex_);
        const bool wasCancelled = cancel_.load(std::memory_order_relaxed);
        if (builtWorld && !wasCancelled && !discarded_) {
            pausedPlanet_.reset();
            pausedGlobeMesh_ = {};
            built_ = std::move(builtWorld);
            phase_ = LoaderPhase::Idle;
            progress_.phase = LoaderPhase::Idle;
            progress_.fraction = 1.0f;
            progress_.stage = "Ready";
            progress_.etaSeconds = 0.0;
            progress_.active = false;
        } else {
            failed_ = !discarded_ && !wasCancelled;
            if (pausedPlanet_ && !discarded_) {
                phase_ = LoaderPhase::PausedOnGlobe;
                progress_.phase = LoaderPhase::PausedOnGlobe;
                progress_.stage = "Paused on globe";
            } else {
                phase_ = LoaderPhase::Idle;
                progress_.phase = LoaderPhase::Idle;
            }
            progress_.active = false;
        }
        loading_ = false;
    });
}

void WorldLoader::start(uint64_t seed, double ageYears, bool autoLand, bool forceReadDiskCache) {
    std::lock_guard lock(mutex_);
    if (loading_) {
        pending_ = Request{seed, ageYears, autoLand, forceReadDiskCache};
        resumeTargetAge_ = ageYears;
        liveGlobe_.reset();
        built_.reset();
        pausedPlanet_.reset();
        pausedGlobeMesh_ = {};
        progress_ = {};
        progress_.phase = LoaderPhase::Evolving;
        progress_.stage = "Switching world...";
        progress_.targetYears = ageYears;
        progress_.etaSeconds = -1.0;
        progress_.active = true;
        cancel_.store(true, std::memory_order_relaxed);
        evoAbort_.store(true, std::memory_order_relaxed);
        return;
    }
    pending_.reset();
    resumeTargetAge_ = ageYears;
    launchEvolutionLocked({seed, ageYears, autoLand, forceReadDiskCache}, nullptr);
}

void WorldLoader::requestStop() {
    std::lock_guard lock(mutex_);
    if (!loading_ || phase_ != LoaderPhase::Evolving) return;
    stopRequested_.store(true, std::memory_order_relaxed);
    evoAbort_.store(true, std::memory_order_relaxed);
    progress_.stopRequested = true;
    progress_.stage = "Finishing current step...";
}

void WorldLoader::resumeEvolution() {
    std::lock_guard lock(mutex_);
    if (loading_ || phase_ != LoaderPhase::PausedOnGlobe || !pausedPlanet_) return;
    const double target = std::max(pausedTargetAge_, resumeTargetAge_);
    const planet::PlanetSummary s = planet::planetMeta(*pausedPlanet_);
    if (s.ageYears + s.pendingYears + 1.0 >= target) return;
    auto resume = pausedPlanet_;
    launchEvolutionLocked({pausedSeed_, target, /*autoLand=*/false}, std::move(resume));
}

void WorldLoader::stepAge(double deltaYears) {
    std::lock_guard lock(mutex_);
    if (loading_ || phase_ != LoaderPhase::PausedOnGlobe || !pausedPlanet_) return;
    const planet::PlanetSummary s = planet::planetMeta(*pausedPlanet_);
    const double current = s.ageYears + s.pendingYears;
    const double nextAge = std::clamp(current + deltaYears, 0.0, 12.2e9);
    if (std::abs(nextAge - current) < 0.5) return;
    auto resume = nextAge >= current ? pausedPlanet_ : nullptr;
    launchEvolutionLocked({pausedSeed_, nextAge, /*autoLand=*/false}, std::move(resume));
}

bool WorldLoader::landAt(std::optional<geometry::Vec3> landingDir) {
    std::lock_guard lock(mutex_);
    if (loading_ || phase_ != LoaderPhase::PausedOnGlobe || !pausedPlanet_) return false;
    auto planet = pausedPlanet_;
    planet::GlobeMeshData mesh = pausedGlobeMesh_;
    launchLandingLocked(std::move(planet), std::move(mesh), landingDir);
    return true;
}

void WorldLoader::discard() {
    std::lock_guard lock(mutex_);
    pending_.reset();
    built_.reset();
    liveGlobe_.reset();
    pausedPlanet_.reset();
    pausedGlobeMesh_ = {};
    failed_ = false;
    discarded_ = true;
    if (loading_) {
        cancel_.store(true, std::memory_order_relaxed);
        evoAbort_.store(true, std::memory_order_relaxed);
    } else {
        phase_ = LoaderPhase::Idle;
        progress_.phase = LoaderPhase::Idle;
        progress_.active = false;
    }
}

std::optional<LiveGlobeUpdate> WorldLoader::takeLiveGlobe() {
    std::lock_guard lock(mutex_);
    return std::exchange(liveGlobe_, std::nullopt);
}

std::optional<WorldLoader::LoadedWorld> WorldLoader::takeIfReady() {
    std::lock_guard lock(mutex_);
    if (loading_) return std::nullopt;
    if (pending_) {
        const Request next = *pending_;
        pending_.reset();
        launchEvolutionLocked(next, nullptr);
        return std::nullopt;
    }
    return std::exchange(built_, std::nullopt);
}

bool WorldLoader::takeFailure() {
    std::lock_guard lock(mutex_);
    return !loading_ && !pending_ && std::exchange(failed_, false);
}

LoaderPhase WorldLoader::phase() const {
    std::lock_guard lock(mutex_);
    return phase_;
}

LoadProgress WorldLoader::progress() const {
    std::lock_guard lock(mutex_);
    LoadProgress snapshot = progress_;
    if (snapshot.active && snapshot.etaSeconds > 0.0) {
        const double since = std::chrono::duration<double>(std::chrono::steady_clock::now() - lastProgressAt_).count();
        snapshot.etaSeconds = std::max(1.0, snapshot.etaSeconds - std::max(0.0, since));
    }
    return snapshot;
}

} // namespace derivean::app
