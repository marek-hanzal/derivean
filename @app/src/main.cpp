// Cohesive native SDL3 + SDL_GPU + SDL_Audio + RmlUi desktop entry point, async planet loader, and pipelined Sim/Render loop (550 lines).
#include "game/type/Game.hpp"
#include "input/type/InputState.hpp"
#include "runtime/fn/FrameBench.hpp"
#include "runtime/service/SimThread.hpp"
#include "service/AudioEngine.hpp"
#include "service/WorldRenderer.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "threads/type/Threads.hpp"
#include "ui/fn/WorldInputParse.hpp"
#include "ui/service/GameUi.hpp"

#include <SDL3/SDL.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <string_view>
#include <thread>
#include <utility>

namespace {

constexpr double kDefaultAgeYears = 4.6e9;

uint64_t sanitizeSeed(uint64_t seed) {
    return seed == 0 ? 1 : seed;
}

double sanitizeAge(double ageYears) {
    return std::isfinite(ageYears) ? std::clamp(ageYears, derivean::app::kMinWorldAgeYears, derivean::app::kMaxWorldAgeYears) : kDefaultAgeYears;
}

struct AsyncWorldLoader {
    struct LoadedWorld {
        std::unique_ptr<derivean::Game> game;
        derivean::sim::GlobeMeshData globeMesh;
        bool isHadean{};
        double loadMs{};
        uint64_t seed{};
        double ageYears{};
    };

    std::mutex mu;
    std::optional<LoadedWorld> built;
    std::optional<std::pair<uint64_t, double>> pending;
    bool loading{false};
    std::thread worker;

    void join() {
        if (worker.joinable()) worker.join();
    }

    ~AsyncWorldLoader() {
        join();
    }

    void launchLocked(uint64_t seed, double ageYears) {
        if (worker.joinable()) worker.join();
        const uint64_t cleanSeed = sanitizeSeed(seed);
        const double cleanAge = sanitizeAge(ageYears);
        built.reset();
        loading = true;
        worker = std::thread([this, cleanSeed, cleanAge] {
            derivean::nameCallingThread("derivean-load");
            const auto t0 = std::chrono::steady_clock::now();
            std::optional<LoadedWorld> result;
            try {
                derivean::PlanetOptions opts{};
                opts.seed = cleanSeed;
                opts.age = cleanAge;
                auto g = std::make_unique<derivean::Game>(opts);
                // Bake the 3D orbital globe relief mesh in parallel off the main thread so startup has zero stall.
                derivean::sim::Workers* pool = g->nature.crew ? &*g->nature.crew : nullptr;
                derivean::sim::GlobeMeshData mesh = derivean::sim::buildGlobeMesh(g->nature.sphere, pool);
                const bool hadean = (g->nature.sphere.planet.surfaceWater <= 0.0) || (mesh.seaLevel < -50000.0);
                const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
                result = LoadedWorld{std::move(g), std::move(mesh), hadean, ms, cleanSeed, cleanAge};
            } catch (const std::exception& e) {
                std::fprintf(stderr, "[loader] Planet build failed: %s\n", e.what());
            } catch (...) {
                std::fprintf(stderr, "[loader] Planet build failed with unknown exception\n");
            }
            std::lock_guard<std::mutex> lock(mu);
            if (result) built = std::move(result);
            loading = false;
        });
    }

    void start(uint64_t seed, double ageYears) {
        std::lock_guard<std::mutex> lock(mu);
        if (loading) {
            pending = {seed, ageYears};
            return;
        }
        pending.reset();
        launchLocked(seed, ageYears);
    }

    std::optional<LoadedWorld> takeIfReady() {
        std::lock_guard<std::mutex> lock(mu);
        if (loading) return std::nullopt;
        if (pending) {
            const auto [nextSeed, nextAge] = *pending;
            pending.reset();
            launchLocked(nextSeed, nextAge);
            return std::nullopt;
        }
        if (!built) return std::nullopt;
        auto out = std::move(built);
        built.reset();
        return out;
    }
};

} // namespace

int main(int argc, char** argv) {
    derivean::nameCallingThread("derivean-main");
    derivean::favourCallingThread();

    uint64_t worldSeed = 42;
    double worldAge = kDefaultAgeYears;
    bool smokeExit = false;
    const char* screenshotPath = nullptr;
    double jumpHours = 0.0;
    double startTimeRate = 1.0;
    float startYawDeg = 0.0f;
    float startPitchDeg = 0.0f;
    bool hasStartTeleport = false;
    double startLatDeg = 0.0, startLonDeg = 0.0;
    double startEyeOffsetM = 0.0;
    bool openPerfOnStart = false;
    bool openInspectOnStart = false;
    bool openMenuOnStart = false;
    bool openGlobeOnStart = false;
    bool openVolcanoesOnStart = false;
    int startGlobeLens = 0;
    bool startGlobePlates = false;
    bool startGlobeUnlit = false;
    derivean::app::FrameBench bench{};
    for (int i = 1; i < argc; ++i) {
        const std::string_view arg(argv[i]);
        if (arg == "--smoke") smokeExit = true;
        else if (arg == "--seed" && i + 1 < argc) worldSeed = sanitizeSeed(std::strtoull(argv[++i], nullptr, 10));
        else if (arg == "--age" && i + 1 < argc) {
            const char* raw = argv[++i];
            char* end = nullptr;
            const double parsed = std::strtod(raw, &end);
            if (end != raw && *end == '\0') worldAge = sanitizeAge(parsed);
        }
        else if (arg == "--age-ma" && i + 1 < argc) {
            const char* raw = argv[++i];
            char* end = nullptr;
            const double parsed = std::strtod(raw, &end);
            if (end != raw && *end == '\0') worldAge = sanitizeAge(parsed * 1e6);
        }
        else if (arg == "--screenshot" && i + 1 < argc) { screenshotPath = argv[++i]; smokeExit = true; }
        else if (arg == "--jump-hours" && i + 1 < argc) jumpHours = std::strtod(argv[++i], nullptr);
        else if (arg == "--time-rate" && i + 1 < argc) startTimeRate = std::strtod(argv[++i], nullptr);
        else if (arg == "--yaw" && i + 1 < argc) startYawDeg = std::strtof(argv[++i], nullptr);
        else if (arg == "--pitch" && i + 1 < argc) startPitchDeg = std::strtof(argv[++i], nullptr);
        else if (arg == "--teleport" && i + 2 < argc) {
            hasStartTeleport = true;
            startLatDeg = std::strtod(argv[++i], nullptr);
            startLonDeg = std::strtod(argv[++i], nullptr);
        }
        else if (arg == "--eye-offset" && i + 1 < argc) startEyeOffsetM = std::strtod(argv[++i], nullptr);
        else if (arg == "--perf") openPerfOnStart = true;
        else if (arg == "--inspect") openInspectOnStart = true;
        else if (arg == "--menu") openMenuOnStart = true;
        else if (arg == "--globe") openGlobeOnStart = true;
        else if (arg == "--volcanoes") { openGlobeOnStart = true; openVolcanoesOnStart = true; }
        else if (arg == "--lens" && i + 1 < argc) startGlobeLens = std::clamp(std::atoi(argv[++i]), 0, 7);
        else if (arg == "--plates") startGlobePlates = true;
        else if (arg == "--unlit") startGlobeUnlit = true;
        else if (arg == "--bench" && i + 1 < argc) { bench.targetFrames = std::max(1, std::atoi(argv[++i])); smokeExit = true; }
        else if (arg == "--bench-fly") bench.fly = true;
    }

    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }
    // Audio subsystem is optional so headless smoke tests never fail without an audio device.
    if (!smokeExit && !SDL_InitSubSystem(SDL_INIT_AUDIO)) {
        std::fprintf(stderr, "[audio] SDL_INIT_AUDIO unavailable: %s\n", SDL_GetError());
    }

    SDL_WindowFlags winFlags = SDL_WINDOW_RESIZABLE | (smokeExit ? SDL_WINDOW_HIDDEN : SDL_WINDOW_HIGH_PIXEL_DENSITY);

    SDL_Window* window = SDL_CreateWindow("DeRivean", 1440, 900, winFlags);
    if (!window) {
        std::fprintf(stderr, "SDL_CreateWindow failed: %s\n", SDL_GetError());
        SDL_Quit();
        return 1;
    }

    // Launch planet evolution immediately on background threads so it overlaps Metal pipeline/texture init,
    // Opus audio decode, and RmlUi initialization on the main thread.
    AsyncWorldLoader loader;
    loader.start(worldSeed, worldAge);

    derivean::render::WorldRenderer renderer;
    if (!renderer.init(window)) {
        std::fprintf(stderr, "WorldRenderer init failed\n");
        loader.join();
        SDL_DestroyWindow(window);
        SDL_Quit();
        return 1;
    }

    int pxW = 1440, pxH = 900, logW = 1440, logH = 900;
    SDL_GetWindowSizeInPixels(window, &pxW, &pxH);
    SDL_GetWindowSize(window, &logW, &logH);
    float pixelScale = logW > 0 ? float(pxW) / float(logW) : 1.0f;

    derivean::app::InputState input{};
    input.yaw = startYawDeg * 0.0174532925f;
    input.pitch = std::clamp(startPitchDeg * 0.0174532925f, -1.52f, 1.52f);
    if (hasStartTeleport) {
        const double lat = startLatDeg * 0.017453292519943295;
        const double lon = startLonDeg * 0.017453292519943295;
        input.queuedTeleportSphere = derivean::sim::Vec3{
            std::cos(lat) * std::cos(lon), std::cos(lat) * std::sin(lon), std::sin(lat)
        };
    }
    input.showPerf = openPerfOnStart;
    input.showInspect = openInspectOnStart;
    input.menuOpen = openMenuOnStart;
    input.globeOpen = openGlobeOnStart;
    input.globeVolcanoes = openVolcanoesOnStart;
    input.globeView.lens = startGlobeLens;
    input.globeView.showPlates = startGlobePlates;
    input.globeView.unlit = startGlobeUnlit;
    input.timeRate = startTimeRate;
    input.queuedTimeJump = jumpHours * 3600.0;
    derivean::app::SimThread simThread;
    bool simFlying = false;
    derivean::sim::Vec3 lastAnchorUp{0.0, 0.0, 1.0};
    double lastDayOfYear = 172.0;

    derivean::audio::AudioEngine audio;
    audio.init(!smokeExit);

    auto startPlanetLoad = [&](uint64_t nextSeed, double nextAge) {
        const uint64_t cleanSeed = sanitizeSeed(nextSeed);
        const double cleanAge = sanitizeAge(nextAge);
        worldSeed = cleanSeed;
        worldAge = cleanAge;
        simThread.stop();
        simFlying = false;
        renderer.resetWorld();
        audio.resetWorld();
        input.menuOpen = false;
        input.globeOpen = false;
        input.digHolding = false;
        input.queuedTimeJump = 0.0;
        input.queuedCalendarTarget.reset();
        input.queuedTeleportSphere.reset();
        input.queuedFlyToggle = false;
        input.queuedJump = false;
        input.queuedDig = false;
        input.queuedPlace = false;
        input.queuedTeleportAim = false;
        input.lastSpaceDownSec = -1e9;
        input.hasBasis = false;
        SDL_SetWindowRelativeMouseMode(window, false);
        loader.start(cleanSeed, cleanAge);
    };

    derivean::app::GameUi ui;
    derivean::app::UiCallbacks uiCb{};
    uiCb.onResume = [&] {
        input.menuOpen = false;
        SDL_SetWindowRelativeMouseMode(window, true);
    };
    uiCb.onBuildWorld = [&](uint64_t nextSeed, double nextAge) {
        startPlanetLoad(nextSeed == 0 ? 1 : nextSeed, nextAge);
    };
    uiCb.onJumpToSeasonDay = [&](double targetDay) {
        double deltaDays = targetDay - lastDayOfYear;
        if (deltaDays <= 1.0) deltaDays += 365.2422;
        input.queuedTimeJump += deltaDays * 86400.0;
    };
    uiCb.onTimeJump = [&](double sec) { input.queuedTimeJump += sec; };
    uiCb.onSetTimeRate = [&](double rate) { input.timeRate = rate; };
    uiCb.onToggleMute = [&] { audio.setMuted(!audio.isMuted()); };
    uiCb.onQuit = [&] { input.quitRequested = true; };
    uiCb.onSetGlobeLens = [&](int lens) { input.globeView.lens = std::clamp(lens, 0, 7); };
    uiCb.onToggleGlobePlates = [&] { input.globeView.showPlates = !input.globeView.showPlates; };
    uiCb.onToggleGlobePins = [&] { input.globeView.showWeatherPins = !input.globeView.showWeatherPins; };
    uiCb.onToggleGlobeScale = [&] { input.globeView.showScale = !input.globeView.showScale; };
    uiCb.onToggleGlobeGrid = [&] { input.globeView.showGrid = !input.globeView.showGrid; };
    uiCb.onToggleGlobeUnlit = [&] { input.globeView.unlit = !input.globeView.unlit; };
    uiCb.onToggleGlobeVolcanoes = [&] { input.globeVolcanoes = !input.globeVolcanoes; };
    uiCb.onJumpToEruption = [&](double seconds) {
        input.timeRate = 0.0;
        input.queuedCalendarTarget = seconds;
    };
    uiCb.onGlobeCentre = [&] { input.globeCentreRequested = true; };
    uiCb.onFocusGlobeTarget = [&](derivean::sim::Vec3 dir) {
        input.globeView.yaw = float(std::atan2(dir.y, dir.x));
        input.globeView.pitch = std::clamp(float(std::asin(std::clamp(dir.z, -1.0, 1.0))), -1.48f, 1.48f);
        input.globeView.distance = std::min(input.globeView.distance, 1.85f);
    };
    uiCb.onTeleportGlobeTarget = [&](derivean::sim::Vec3 dir) {
        input.queuedTeleportSphere = dir;
        input.globeOpen = false;
        input.globeDragging = false;
        SDL_SetWindowRelativeMouseMode(window, true);
    };

    if (!ui.init(renderer.device(), renderer.swapchainFormat(), uint32_t(pxW), uint32_t(pxH), pixelScale, std::move(uiCb))) {
        std::fprintf(stderr, "GameUi init failed\n");
        loader.join();
        audio.destroy();
        renderer.destroy();
        SDL_DestroyWindow(window);
        SDL_Quit();
        return 1;
    }

    auto lastTime = std::chrono::steady_clock::now();
    const auto startTime = lastTime;
    float currentFov = 62.0f;
    float smoothFps = 60.0f;
    float smoothMs = 16.6f;
    int smokeFrames = 0;
    std::optional<std::chrono::steady_clock::time_point> captureStarted;
    const bool benchmarkPausedSeek = bench.enabled() && jumpHours > 0.0 && startTimeRate <= 0.001;

    int exitCode = 0;
    bool textInputActive = false;
    while (!input.quitRequested) {
        const auto frameStart = std::chrono::steady_clock::now();
        SDL_Event ev;
        while (SDL_PollEvent(&ev)) {
            if (ev.type == SDL_EVENT_QUIT) {
                input.quitRequested = true;
                continue;
            }
            if (simThread.active()) {
                derivean::app::handleInputEvent(input, ev, window);
            }
            const bool isKeyOrText = (ev.type == SDL_EVENT_KEY_DOWN || ev.type == SDL_EVENT_KEY_UP || ev.type == SDL_EVENT_TEXT_INPUT);
            if (isKeyOrText ? input.menuOpen : (input.menuOpen || input.globeOpen || !simThread.active())) {
                ui.handleEvent(ev, pixelScale);
            }
        }
        const bool wantTextInput = input.menuOpen && !smokeExit;
        if (wantTextInput != textInputActive) {
            textInputActive = wantTextInput;
            if (textInputActive) SDL_StartTextInput(window);
            else SDL_StopTextInput(window);
        }

        if (!simThread.active()) {
            if (auto loaded = loader.takeIfReady()) {
                worldSeed = loaded->seed;
                worldAge = loaded->ageYears;
                bench.loadMs = loaded->loadMs;
                renderer.setPlanetMesh(loaded->globeMesh, loaded->isHadean);
                lastAnchorUp = loaded->game->anchor.up;
                simFlying = loaded->game->flying;
                input.globeView.yaw = float(std::atan2(lastAnchorUp.y, lastAnchorUp.x));
                input.globeView.pitch = std::clamp(float(std::asin(std::clamp(lastAnchorUp.z, -1.0, 1.0))), -1.48f, 1.48f);
                if (!smokeExit && !input.globeOpen && !input.menuOpen) {
                    SDL_SetWindowRelativeMouseMode(window, true);
                }
                if (bench.enabled() && bench.fly) {
                    input.queuedFlyToggle = true;
                }
                simThread.start(std::move(loaded->game));
                // Prime the 1-frame Sim/Render pipeline immediately.
                derivean::Command primeCmd = derivean::app::buildEngineCommand(input, 1.0 / 60.0, simFlying);
                const bool primeInspect = input.showInspect && !input.globeOpen && !input.menuOpen;
                simThread.submit(primeCmd, primeInspect);
            }
        }
        if (simThread.active() && input.globeCentreRequested) {
            input.globeView.yaw = float(std::atan2(lastAnchorUp.y, lastAnchorUp.x));
            input.globeView.pitch = std::clamp(float(std::asin(std::clamp(lastAnchorUp.z, -1.0, 1.0))), -1.48f, 1.48f);
            input.globeCentreRequested = false;
        }

        const auto now = std::chrono::steady_clock::now();
        const float dt = std::clamp(std::chrono::duration<float>(now - lastTime).count(), 0.001f, 0.05f);
        const float elapsedSec = std::chrono::duration<float>(now - startTime).count();
        lastTime = now;

        smoothMs = smoothMs * 0.92f + (dt * 1000.0f) * 0.08f;
        smoothFps = smoothMs > 0.01f ? (1000.0f / smoothMs) : 60.0f;

        SDL_GetWindowSizeInPixels(window, &pxW, &pxH);
        SDL_GetWindowSize(window, &logW, &logH);
        pixelScale = logW > 0 ? float(pxW) / float(logW) : 1.0f;

        const float desiredFov = derivean::app::targetFovDeg(input);
        currentFov += (desiredFov - currentFov) * std::min(1.0f, dt * 12.0f);

        std::optional<derivean::app::SimStepResult> step;
        derivean::render::CameraInput camIn{};
        if (simThread.active()) {
            step = simThread.takeCompleted(true);
            if (step && step->frame) {
                simFlying = step->flying;
                lastAnchorUp = step->anchorUp;
                lastDayOfYear = step->frame->dayOfYear;
                derivean::app::syncInputBasis(input, step->frame->sphere);

                // Dispatch frame N+1 onto the dedicated SimThread immediately so simulation overlaps GPU rendering of frame N.
                derivean::Command nextCmd = derivean::app::buildEngineCommand(input, double(dt), simFlying);
                if (bench.enabled() && bench.fly && !input.globeOpen) {
                    input.yaw += 0.004f;
                    const float cy = std::cos(input.yaw), sy = std::sin(input.yaw);
                    nextCmd.x = -sy;
                    nextCmd.z = -cy;
                    nextCmd.boost = true;
                    nextCmd.ascend = bench.seenFrames < 25 ? 1.0f : 0.0f;
                    nextCmd.direction = {-double(sy), -0.12, -double(cy)};
                }
                const bool wantInspect = input.showInspect && !input.globeOpen && !input.menuOpen;
                simThread.submit(nextCmd, wantInspect);

                camIn.worldEye = step->frame->eye;
                if (startEyeOffsetM != 0.0) {
                    camIn.worldEye[1] += startEyeOffsetM;
                    step->frame->eye[1] += startEyeOffsetM;
                    if (step->frame->waterDepth) {
                        const float d = *step->frame->waterDepth - float(startEyeOffsetM);
                        if (d > 0.0f) *step->frame->waterDepth = d;
                        else step->frame->waterDepth.reset();
                    }
                    if (step->frame->eyeWaterDepth) {
                        const float d = *step->frame->eyeWaterDepth - float(startEyeOffsetM);
                        if (d > 0.0f) *step->frame->eyeWaterDepth = d;
                        else step->frame->eyeWaterDepth.reset();
                    }
                }
                camIn.yaw = input.yaw;
                camIn.pitch = input.pitch;
                camIn.fovDeg = currentFov;
            }
        }

        const derivean::Frame* framePtr = (step && step->frame) ? step->frame.get() : nullptr;
        const derivean::sim::SpherePlanet* planetPtr = step ? step->globe.planet.get() : nullptr;
        const std::vector<derivean::sim::StormCell>* stormsPtr = step ? &step->globe.storms : nullptr;
        const std::vector<derivean::sim::GeoEvent>* eventsPtr = step ? &step->globe.activeEvents : nullptr;
        const std::vector<derivean::sim::ImpactEvent>* impactsPtr = step ? &step->globe.activeImpacts : nullptr;
        const derivean::Inspection* inspPtr = (step && step->inspection) ? &(*step->inspection) : nullptr;

        derivean::render::RenderOptions rOpts{};
        rOpts.globeMode = input.globeOpen;
        rOpts.globeView = input.globeView;
        rOpts.flashlight = input.flashlight;
        rOpts.elapsedSec = elapsedSec;
        rOpts.pixelScale = pixelScale;

        const derivean::audio::ListenerPose listener{
            framePtr ? framePtr->eye : derivean::Position{}, input.yaw, input.pitch};
        audio.update(framePtr, listener, dt, input.menuOpen || input.globeOpen);

        ui.update(framePtr, planetPtr, stormsPtr, eventsPtr, impactsPtr, inspPtr, input, renderer.diagnostics(), audio.stats(), worldSeed, worldAge,
                  smoothFps, smoothMs, uint32_t(pxW), uint32_t(pxH), pixelScale);

        renderer.renderFrame(framePtr, camIn, rOpts, dt,
                             [&](SDL_GPUCommandBuffer* cmdBuf, SDL_GPUTexture* swap, uint32_t sw, uint32_t sh) {
                                 ui.render(cmdBuf, swap, sw, sh);
                             });

        if (bench.enabled() && framePtr) {
            if (benchmarkPausedSeek && !framePtr->volcanicFlowsReady) {
                if (!captureStarted) captureStarted = frameStart;
                if (frameStart - *captureStarted > std::chrono::seconds(45)) {
                    std::fprintf(stderr, "Benchmark terrain still catching up with volcanic ground flows\n");
                    exitCode = 1;
                    break;
                }
                continue;
            }
            const double wallMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - frameStart).count();
            bench.record(wallMs, framePtr->nativeMs);
            if (bench.finished()) {
                bench.printSummary();
                break;
            }
        } else if (smokeExit && framePtr) {
            ++smokeFrames;
            bool worldSettled = true;
            if (screenshotPath && !input.globeOpen && !input.menuOpen) {
                if (!captureStarted) captureStarted = frameStart;
                const bool flowSettled = input.timeRate > 0.001 || framePtr->volcanicFlowsReady;
                if (!flowSettled && frameStart - *captureStarted > std::chrono::seconds(45)) {
                    std::fprintf(stderr, "Screenshot terrain still catching up with volcanic ground flows\n");
                    exitCode = 1;
                    break;
                }
                bool hasFineCubes = false;
                for (const auto& lv : framePtr->cubeLevels) {
                    if (lv.level <= 2 && lv.box.has_value()) { hasFineCubes = true; break; }
                }
                worldSettled = flowSettled &&
                    ((smokeFrames >= 45 && framePtr->voxelBox.has_value() && hasFineCubes && framePtr->pendingChunks == 0)
                     || smokeFrames >= 420);
            } else {
                worldSettled = smokeFrames >= (screenshotPath ? 45 : 5);
            }
            if (worldSettled) {
                if (screenshotPath) {
                    // Warm up and capture crisp 1440x900 native screenshot including RmlUi overlay.
                    ui.update(framePtr, planetPtr, stormsPtr, eventsPtr, impactsPtr, inspPtr, input, renderer.diagnostics(), audio.stats(), worldSeed, worldAge,
                              smoothFps, smoothMs, 1440, 900, 1.0f);
                    const bool saved = renderer.captureFramePng(
                        screenshotPath, 1440, 900, framePtr, camIn, rOpts, dt,
                        [&](SDL_GPUCommandBuffer* cmdBuf, SDL_GPUTexture* target, uint32_t sw, uint32_t sh) {
                            ui.render(cmdBuf, target, sw, sh);
                        });
                    std::printf("Screenshot %s: %s\n", screenshotPath, saved ? "OK" : "FAILED");
                    if (!saved) exitCode = 1;
                }
                const auto d = renderer.diagnostics();
                std::printf("DeRivean native smoke OK | driver=%s | faces=%llu | water=%llu | draws=%u | exp=%.2f\n",
                            d.gpuDriver,
                            static_cast<unsigned long long>(d.terrainFaces),
                            static_cast<unsigned long long>(d.waterFaces),
                            d.drawCalls, d.exposure);
                break;
            }
        }
    }

    simThread.stop();
    loader.join();
    audio.destroy();
    ui.destroy();
    renderer.destroy();
    SDL_DestroyWindow(window);
    SDL_Quit();
    return exitCode;
}
