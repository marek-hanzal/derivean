// Cohesive background world evolution, live 3D globe preview streaming, disk checkpointing, and landing orchestrator (633 lines).
#include "runtime/service/WorldLoader.hpp"

#include "astronomy/fn/DeepTime.hpp"
#include "core/service/Workers.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/GlobeMesh.hpp"
#include "planet/fn/WorldQuery.hpp"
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

constexpr int kDefaultIcoLevel = planet::DefaultGridLevel;
constexpr double kLiveGlobeIntervalSec = 0.28;
constexpr double kCheckpointIntervalYears = 500.0e6;

bool isCheckpointCacheDisabledByEnv() {
    const char* val = std::getenv("DERIVEAN_DISABLE_CHECKPOINT_CACHE");
    if (!val || val[0] == '\0') return false;
    return std::strcmp(val, "0") != 0
        && std::strcmp(val, "false") != 0
        && std::strcmp(val, "FALSE") != 0;
}

const char* stageLabelFor(const planet::Planet& planet) {
    const bool hasOcean = planet.ocean.surfaceWater > 0.0;
    if (!planet.state.magmaOceanClosed) {
        return hasOcean ? "Ocean condensation" : "Magma ocean cooling";
    }
    if (!hasOcean) {
        return planet.climate.surfaceKelvin > 1200.0 ? "Red giant remelting" : "Dry stagnant lid";
    }
    if (planet.climate.surfaceKelvin > 335.0) return "Moist greenhouse";
    return "Plate tectonics";
}

double computeLandPct(const planet::Planet& planet) {
    const size_t n = planet.topography.elevation.size();
    if (n == 0) return 0.0;
    const bool hasOcean = planet.ocean.surfaceWater > 0.0 && planet.ocean.seaLevel > -50000.0;
    if (!hasOcean) return planet.state.magmaOceanClosed ? 100.0 : 0.0;
    size_t dry = 0;
    if (planet.ocean.oceanWet.size() == n) {
        for (size_t i = 0; i < n; ++i) {
            if (!planet.ocean.oceanWet[i]) ++dry;
        }
    } else {
        for (size_t i = 0; i < n; ++i) {
            if (double(planet.topography.elevation[i]) > planet.ocean.seaLevel) ++dry;
        }
    }
    return 100.0 * double(dry) / double(n);
}

void populateTelemetry(LoadProgress& out, const planet::Planet& planet) {
    out.surfaceKelvin = planet.climate.surfaceKelvin;
    out.co2Bar = planet.state.co2Bar;
    out.landPct = computeLandPct(planet);
    out.lithosphereKm = planet.state.lithosphereM * 0.001;
    out.hasOcean = planet.ocean.surfaceWater > 0.0;
    out.magmaOceanClosed = planet.state.magmaOceanClosed;
    out.eventCount = planet.events.events.size();
}

// Lightweight read-only snapshot for live 0.28 s globe previews: copies only the fields
// read by GameUi hover (`sampleSphereTerrain`), VolcanoInspector, and PlanetaryEvents,
// skipping heavy `tectonics` (tens of thousands of underthrust vectors), `mantle`, `velocity`,
// and ocean-solver arrays so neither the worker nor the render thread pays 50k+ malloc/free per frame.
std::shared_ptr<const planet::Planet> makeGlobePreviewSnapshot(const planet::Planet& pl) {
    auto snap = std::make_shared<planet::Planet>();
    snap->grid = pl.grid;
    snap->seed = pl.seed;
    snap->time = pl.time;
    snap->pendingYears = pl.pendingYears;
    snap->ocean.seaLevel = pl.ocean.seaLevel;
    snap->ocean.surfaceWater = pl.ocean.surfaceWater;
    snap->hydrology.freshwaterVolume = pl.hydrology.freshwaterVolume;
    snap->climate.surfaceKelvin = pl.climate.surfaceKelvin;
    snap->primitiveSilicaMassFraction = pl.primitiveSilicaMassFraction;
    snap->state = pl.state;
    snap->topography.elevation = pl.topography.elevation;
    snap->crust.geotherm = pl.crust.geotherm;
    snap->crust.digFloor = pl.crust.digFloor;
    snap->crust.basement = pl.crust.basement;
    snap->crust.felsic = pl.crust.felsic;
    snap->crust.basalt = pl.crust.basalt;
    snap->crust.sediment = pl.crust.sediment;
    snap->crust.basaltSediment = pl.crust.basaltSediment;
    snap->crust.magmaShare = pl.crust.magmaShare;
    snap->lid.solidLid = pl.lid.solidLid;
    snap->climate.temperature = pl.climate.temperature;
    snap->climate.precipitation = pl.climate.precipitation;
    snap->topography.macroGrad = pl.topography.macroGrad;
    snap->topography.curvature = pl.topography.curvature;
    snap->ocean.marinePoolLevel = pl.ocean.marinePoolLevel;
    snap->ocean.oceanMask = pl.ocean.oceanMask;
    snap->hydrology.freshwaterLevel = pl.hydrology.freshwaterLevel;
    snap->hydrology.riverDischarge = pl.hydrology.riverDischarge;
    snap->crust.magmaticCrust = pl.crust.magmaticCrust;
    snap->crust.alteredCrust = pl.crust.alteredCrust;
    snap->impacts.craters = pl.impacts.craters;
    snap->volcanism.vents = pl.volcanism.vents;
    snap->events = pl.events;
    snap->landform = pl.landform;
    snap->riverWater = pl.riverWater;
    snap->volcanicDeposits = pl.volcanicDeposits;
    return snap;
}

void syncRotationClock(planet::Planet& planet) {
    const astronomy::PlanetaryRotation rot = astronomy::planetaryRotationAt(planet.time);
    planet.mantle.dayHours = rot.dayHours;
    planet.mantle.omega = rot.omegaRadPerSec;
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
    std::erase_if(checkpoints_, [&](const auto& p) { return p->seed == saved->seed && p->time == saved->time; });
    checkpoints_.push_back(std::move(saved));
    constexpr size_t maxCheckpoints = 8;
    if (checkpoints_.size() > maxCheckpoints) checkpoints_.erase(checkpoints_.begin());
}

void WorldLoader::launchEvolutionLocked(Request request, std::shared_ptr<const planet::Planet> resumeFrom) {
    join();
    auto isUsableCheckpoint = [&](const std::shared_ptr<const planet::Planet>& p) {
        return p && p->seed == request.seed && p->grid && p->grid->level == kDefaultIcoLevel && p->time <= request.ageYears;
    };
    std::shared_ptr<const planet::Planet> ramCheckpoint = isUsableCheckpoint(resumeFrom) ? std::move(resumeFrom) : nullptr;
    if (!ramCheckpoint) {
        for (const auto& saved : checkpoints_) {
            if (isUsableCheckpoint(saved) && (!ramCheckpoint || saved->time > ramCheckpoint->time)) {
                ramCheckpoint = saved;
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

    const double initialStart = ramCheckpoint ? ramCheckpoint->time : 0.0;
    progress_ = {};
    progress_.phase = LoaderPhase::Evolving;
    progress_.stage = ramCheckpoint ? "Resuming from checkpoint" : "Initializing spherical mesh";
    progress_.currentYears = initialStart;
    progress_.targetYears = request.ageYears;
    progress_.etaSeconds = -1.0;
    progress_.active = true;
    if (ramCheckpoint) populateTelemetry(progress_, *ramCheckpoint);
    lastProgressAt_ = std::chrono::steady_clock::now();

    worker_ = std::thread([this, request, ramCheckpoint = std::move(ramCheckpoint)]() mutable {
        nameCallingThread("derivean-load");
        const auto start = std::chrono::steady_clock::now();
        auto prevAt = start;
        double prevRunFrac = 0.0;
        double emaRate = 0.0;
        double startYears = ramCheckpoint ? ramCheckpoint->time : 0.0;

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
            if (ph == LoaderPhase::Evolving && pastWarmup && elapsed >= 0.5 && runFrac > 0.02 && runFrac < 0.999) {
                const double avgRate = runFrac / elapsed;
                const double rate = emaRate > 0.0 ? (0.65 * emaRate + 0.35 * avgRate) : avgRate;
                if (rate > 1e-6) eta = std::max(0.0, (1.0 - runFrac) / rate);
            }
            std::lock_guard lock(mutex_);
            progress_.phase = ph;
            progress_.fraction = clamped;
            progress_.stage = stage ? stage : "";
            progress_.currentYears = currentYears;
            progress_.targetYears = targetYears;
            progress_.etaSeconds = eta;
            progress_.active = (ph == LoaderPhase::Evolving || ph == LoaderPhase::Landing);
            progress_.stopRequested = stopRequested_.load(std::memory_order_relaxed);
            if (planet) populateTelemetry(progress_, *planet);
            lastProgressAt_ = now;
        };

        auto publishGlobe = [&](const planet::Planet& pl, core::Workers* pool, bool fullDetail) {
            planet::GlobeMeshData mesh = planet::buildGlobeMesh(pl, pool, fullDetail);
            auto snap = fullDetail
                ? std::make_shared<const planet::Planet>(pl)
                : makeGlobePreviewSnapshot(pl);
            std::lock_guard lock(mutex_);
            if (!discarded_ && !cancel_.load(std::memory_order_relaxed)) {
                liveGlobe_ = LiveGlobeUpdate{std::move(mesh), std::move(snap), fullDetail};
            }
        };

        std::optional<LoadedWorld> builtWorld;
        std::shared_ptr<const planet::Planet> finalPlanet;
        planet::GlobeMeshData finalMesh;
        bool stopped = false;

        try {
            // Match coordinator thread QoS to Interactive pool workers so tid=0 stays on P-cores.
            core::Workers::setCurrentThreadHints(core::WorkerQos::Interactive, "derivean-ldr");
            // Workers participates on the calling thread, so spawn P-1 helpers (total P threads = P-cores)
            // instead of P+1 to prevent an E-core straggler from stalling every multigrid/CG barrier.
            const unsigned threads = backgroundThreads();
            const unsigned workerThreads = threads > 1 ? threads - 1 : 0;
            core::Workers pool(workerThreads, core::WorkerQos::Interactive, "derivean-evo");

            // Check on-disk checkpoint store only when disk cache reads are enabled and strictly newer than
            // `ramCheckpoint` (header-only filter skips ~400 ms disk decompression when RAM is already ahead).
            const bool cacheDisabledByEnv = isCheckpointCacheDisabledByEnv();
            std::shared_ptr<const planet::Planet> diskCheckpoint;
            if (readDiskCache_ && !cacheDisabledByEnv) {
                const double minDiskAge = ramCheckpoint ? ramCheckpoint->time : -1.0;
                diskCheckpoint = store_.loadNearest(request.seed, kDefaultIcoLevel, request.ageYears, &pool, minDiskAge);
            } else if (cacheDisabledByEnv) {
                std::fprintf(stderr,
                             "[checkpoint] Disk checkpoint cache bypassed (DERIVEAN_DISABLE_CHECKPOINT_CACHE); computing from t = 0\n");
            }
            std::shared_ptr<const planet::Planet> checkpoint = ramCheckpoint;
            if (diskCheckpoint && diskCheckpoint->seed == request.seed
                && diskCheckpoint->grid && diskCheckpoint->grid->level == kDefaultIcoLevel
                && diskCheckpoint->time <= request.ageYears
                && (!checkpoint || diskCheckpoint->time > checkpoint->time)) {
                checkpoint = diskCheckpoint;
            }
            startYears = checkpoint ? checkpoint->time : 0.0;

            planet::Planet planet;
            bool surfacePublished = false;
            if (checkpoint) {
                planet = *checkpoint;
            } else {
                planet = planet::evolvePlanet(request.seed, 0.0, kDefaultIcoLevel, &pool, {}, &evoAbort_);
                surfacePublished = !evoAbort_.load(std::memory_order_relaxed);
            }

            if (!cancel_.load(std::memory_order_relaxed)) {
                // Stream initial globe preview immediately for interactive globe sessions (never overwrite active world during autoLand seeks).
                publishProgress(LoaderPhase::Evolving,
                                request.ageYears > 0.0 ? float(std::clamp(planet.time / request.ageYears, 0.0, 1.0)) : 1.0f,
                                stageLabelFor(planet), planet.time, request.ageYears, &planet);
                if (!request.autoLand) {
                    publishGlobe(planet, &pool, /*fullDetail=*/false);
                }

                auto lastMeshAt = std::chrono::steady_clock::now();
                double lastSavedAge = planet.time;

                if (planet.time < request.ageYears && !evoAbort_.load(std::memory_order_relaxed)) {
                    const planet::EvolutionProgressCallback evoCb = [&](const planet::EvolutionProgress& p) {
                        const double absRatio = p.targetYears > 0.0
                            ? std::clamp(p.currentYears / p.targetYears, 0.0, 1.0)
                            : 1.0;
                        const float frac = request.autoLand ? float(0.02 + 0.86 * absRatio) : float(absRatio);
                        const char* stage = p.planet ? stageLabelFor(*p.planet) : "Plate tectonics";
                        if (stopRequested_.load(std::memory_order_relaxed)) stage = "Finishing current step...";
                        publishProgress(LoaderPhase::Evolving, frac, stage, p.currentYears, p.targetYears, p.planet);

                        if (p.planet && !evoAbort_.load(std::memory_order_relaxed)) {
                            if (!request.autoLand) {
                                const auto now = std::chrono::steady_clock::now();
                                if (std::chrono::duration<double>(now - lastMeshAt).count() >= kLiveGlobeIntervalSec) {
                                    publishGlobe(*p.planet, &pool, /*fullDetail=*/false);
                                    lastMeshAt = now;
                                }
                            }
                            if (!cacheDisabledByEnv
                                && p.planet->time - lastSavedAge >= kCheckpointIntervalYears
                                && p.planet->time + 50.0e6 < request.ageYears) {
                                store_.save(*p.planet);
                                lastSavedAge = p.planet->time;
                            }
                        }
                    };
                    planet = planet::seekPlanet(planet, request.ageYears, &pool, evoCb, &evoAbort_);
                    surfacePublished = !evoAbort_.load(std::memory_order_relaxed);
                } else if (planet.time >= request.ageYears) {
                    // Exact cache hit on committed checkpoint time: clear any stale pendingYears from an earlier target.
                    planet.pendingYears = 0.0;
                    syncRotationClock(planet);
                }

                if (!cancel_.load(std::memory_order_relaxed)) {
                    stopped = stopRequested_.load(std::memory_order_relaxed);
                    if (stopped || !surfacePublished) {
                        if (stopped) planet.pendingYears = 0.0;
                        publishProgress(LoaderPhase::Evolving,
                                        request.ageYears > 0.0 ? float(std::clamp(planet.time / request.ageYears, 0.0, 1.0)) : 1.0f,
                                        "Finalizing planetary surface", planet.time, request.ageYears, &planet);
                        syncRotationClock(planet);
                        planet::publishPlanetSurface(planet, &pool);
                    }

                    if (!cacheDisabledByEnv && planet.time > 0.0) {
                        store_.save(planet);
                    }

                    publishProgress(LoaderPhase::Evolving,
                                    request.autoLand ? 0.88f
                                                     : (request.ageYears > 0.0 ? float(std::clamp(planet.time / request.ageYears, 0.0, 1.0)) : 1.0f),
                                    "Building high-detail globe", planet.time, request.ageYears, &planet);
                    finalMesh = planet::buildGlobeMesh(planet, &pool, /*fullDetail=*/true);
                    finalPlanet = std::make_shared<const planet::Planet>(std::move(planet));

                    if (!request.autoLand || stopped) {
                        std::lock_guard lock(mutex_);
                        if (!discarded_ && !cancel_.load(std::memory_order_relaxed)) {
                            liveGlobe_ = LiveGlobeUpdate{finalMesh, finalPlanet, /*fullDetail=*/true};
                        }
                    }

                    if (request.autoLand && !stopped && !cancel_.load(std::memory_order_relaxed)) {
                        const double effectiveAge = finalPlanet->time + finalPlanet->pendingYears;
                        PlanetOptions options{};
                        options.seed = finalPlanet->seed;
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
                            builtWorld = LoadedWorld{std::move(game), finalMesh, ms, finalPlanet->seed, effectiveAge};
                        }
                    }
                }
            }
        } catch (const std::exception& err) {
            std::fprintf(stderr, "[loader] Planet evolution failed: %s\n", err.what());
        } catch (...) {
            std::fprintf(stderr, "[loader] Planet evolution failed with unknown exception\n");
        }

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
            rememberCheckpointLocked(finalPlanet);
            pausedPlanet_ = finalPlanet;
            pausedGlobeMesh_ = std::move(finalMesh);
            pausedSeed_ = finalPlanet->seed;
            pausedTargetAge_ = request.ageYears;
            if (resumeTargetAge_ < request.ageYears) resumeTargetAge_ = request.ageYears;
            phase_ = LoaderPhase::PausedOnGlobe;
            progress_.phase = LoaderPhase::PausedOnGlobe;
            const double effectiveAge = finalPlanet->time + finalPlanet->pendingYears;
            const double displayTarget = std::max(request.ageYears, resumeTargetAge_);
            progress_.fraction = displayTarget > 0.0
                ? float(std::clamp(effectiveAge / displayTarget, 0.0, 1.0))
                : 1.0f;
            progress_.currentYears = effectiveAge;
            progress_.targetYears = displayTarget;
            progress_.stage = stopped ? "Paused on globe" : "Ready to land";
            progress_.etaSeconds = 0.0;
            progress_.active = false;
            progress_.stopRequested = false;
            populateTelemetry(progress_, *finalPlanet);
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

    const double effectiveAge = planet->time + planet->pendingYears;
    progress_.phase = LoaderPhase::Landing;
    progress_.fraction = 0.15f;
    progress_.stage = "Atmosphere & ocean spin-up";
    progress_.currentYears = effectiveAge;
    progress_.targetYears = effectiveAge;
    progress_.etaSeconds = -1.0;
    progress_.active = true;
    progress_.stopRequested = false;
    populateTelemetry(progress_, *planet);
    lastProgressAt_ = std::chrono::steady_clock::now();

    worker_ = std::thread([this, planet = std::move(planet), fullMesh = std::move(fullMesh), landingDir, effectiveAge]() mutable {
        nameCallingThread("derivean-land");
        const auto start = std::chrono::steady_clock::now();
        std::optional<LoadedWorld> builtWorld;
        try {
            PlanetOptions options{};
            options.seed = planet->seed;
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
                builtWorld = LoadedWorld{std::move(game), std::move(fullMesh), ms, planet->seed, effectiveAge};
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

void WorldLoader::start(uint64_t seed, double ageYears, bool autoLand) {
    std::lock_guard lock(mutex_);
    if (loading_) {
        pending_ = Request{seed, ageYears, autoLand};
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
    launchEvolutionLocked({seed, ageYears, autoLand}, nullptr);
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
    if (pausedPlanet_->time + pausedPlanet_->pendingYears + 1.0 >= target) return;
    auto resume = pausedPlanet_;
    launchEvolutionLocked({pausedSeed_, target, /*autoLand=*/false}, std::move(resume));
}

void WorldLoader::stepAge(double deltaYears) {
    std::lock_guard lock(mutex_);
    if (loading_ || phase_ != LoaderPhase::PausedOnGlobe || !pausedPlanet_) return;
    const double current = pausedPlanet_->time + pausedPlanet_->pendingYears;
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
