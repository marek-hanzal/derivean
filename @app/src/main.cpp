// Cohesive native SDL3 + SDL_GPU + SDL_Audio + RmlUi desktop entry point, async planet loader, and pipelined Sim/Render loop (~422 lines).
#include "game/type/Game.hpp"
#include "input/type/InputState.hpp"
#include "runtime/fn/FrameBench.hpp"
#include "runtime/service/SimThread.hpp"
#include "service/AudioEngine.hpp"
#include "service/WorldRenderer.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "threads/type/Threads.hpp"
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
#include <random>
#include <string>
#include <string_view>
#include <thread>

namespace {

struct LoadedWorld {
    std::unique_ptr<derivean::Game> game;
    derivean::sim::GlobeMeshData globeMesh;
    bool isHadean{};
    double loadMs{};
};

struct AsyncWorldLoader {
    std::mutex mu;
    std::optional<LoadedWorld> built;
    std::atomic<bool> ready{false};
    std::atomic<bool> loading{false};
    std::thread worker;

    ~AsyncWorldLoader() {
        if (worker.joinable()) worker.join();
    }

    void start(uint64_t seed) {
        if (loading.load()) return;
        if (worker.joinable()) worker.join();
        ready.store(false);
        loading.store(true);
        worker = std::thread([this, seed] {
            derivean::nameCallingThread("derivean-load");
            const auto t0 = std::chrono::steady_clock::now();
            try {
                derivean::PlanetOptions opts{};
                opts.seed = seed;
                opts.age = 4.6e9;
                auto g = std::make_unique<derivean::Game>(opts);
                // Bake the 3D orbital globe relief mesh in parallel off the main thread so startup has zero stall.
                derivean::sim::Workers* pool = g->nature.crew ? &*g->nature.crew : nullptr;
                derivean::sim::GlobeMeshData mesh = derivean::sim::buildGlobeMesh(g->nature.sphere, pool);
                const bool hadean = (g->nature.sphere.planet.surfaceWater <= 0.0) || (mesh.seaLevel < -50000.0);
                const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
                {
                    std::lock_guard<std::mutex> lock(mu);
                    built = LoadedWorld{std::move(g), std::move(mesh), hadean, ms};
                }
                ready.store(true);
            } catch (const std::exception& e) {
                std::fprintf(stderr, "[loader] Planet build failed: %s\n", e.what());
            } catch (...) {
                std::fprintf(stderr, "[loader] Planet build failed with unknown exception\n");
            }
            loading.store(false);
        });
    }

    std::optional<LoadedWorld> takeIfReady() {
        if (!ready.load()) return std::nullopt;
        std::lock_guard<std::mutex> lock(mu);
        ready.store(false);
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
    bool openMenuOnStart = false;
    bool openGlobeOnStart = false;
    int startGlobeLens = 0;
    bool startGlobePlates = false;
    bool startGlobeUnlit = false;
    derivean::app::FrameBench bench{};
    for (int i = 1; i < argc; ++i) {
        const std::string_view arg(argv[i]);
        if (arg == "--smoke") smokeExit = true;
        else if (arg == "--seed" && i + 1 < argc) worldSeed = std::strtoull(argv[++i], nullptr, 10);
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
        else if (arg == "--menu") openMenuOnStart = true;
        else if (arg == "--globe") openGlobeOnStart = true;
        else if (arg == "--lens" && i + 1 < argc) startGlobeLens = std::clamp(std::atoi(argv[++i]), 0, 6);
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

    derivean::render::WorldRenderer renderer;
    if (!renderer.init(window)) {
        std::fprintf(stderr, "WorldRenderer init failed\n");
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
    input.menuOpen = openMenuOnStart;
    input.globeOpen = openGlobeOnStart;
    input.globeView.lens = startGlobeLens;
    input.globeView.showPlates = startGlobePlates;
    input.globeView.unlit = startGlobeUnlit;
    input.timeRate = startTimeRate;
    input.queuedTimeJump = jumpHours * 3600.0;
    derivean::app::SimThread simThread;
    bool simFlying = false;
    derivean::sim::Vec3 lastAnchorUp{0.0, 0.0, 1.0};
    AsyncWorldLoader loader;
    loader.start(worldSeed);

    std::mt19937_64 rng(std::random_device{}());

    derivean::audio::AudioEngine audio;
    audio.init(!smokeExit);

    derivean::app::GameUi ui;
    derivean::app::UiCallbacks uiCb{};
    uiCb.onResume = [&] {
        input.menuOpen = false;
        SDL_SetWindowRelativeMouseMode(window, true);
    };
    uiCb.onNewWorld = [&] {
        worldSeed = rng() & 0xFFFFFFULL;
        simThread.stop();
        simFlying = false;
        renderer.resetWorld();
        audio.resetWorld();
        input.menuOpen = false;
        SDL_SetWindowRelativeMouseMode(window, false);
        loader.start(worldSeed);
    };
    uiCb.onTimeJump = [&](double sec) { input.queuedTimeJump += sec; };
    uiCb.onSetTimeRate = [&](double rate) { input.timeRate = rate; };
    uiCb.onToggleMute = [&] { audio.setMuted(!audio.isMuted()); };
    uiCb.onTogglePlain = [&] { input.plainShading = !input.plainShading; };
    uiCb.onTogglePerf = [&] { input.showPerf = !input.showPerf; };
    uiCb.onQuit = [&] { input.quitRequested = true; };
    uiCb.onSetGlobeLens = [&](int lens) { input.globeView.lens = std::clamp(lens, 0, 6); };
    uiCb.onToggleGlobePlates = [&] { input.globeView.showPlates = !input.globeView.showPlates; };
    uiCb.onToggleGlobePins = [&] { input.globeView.showWeatherPins = !input.globeView.showWeatherPins; };
    uiCb.onToggleGlobeScale = [&] { input.globeView.showScale = !input.globeView.showScale; };
    uiCb.onToggleGlobeGrid = [&] { input.globeView.showGrid = !input.globeView.showGrid; };
    uiCb.onToggleGlobeUnlit = [&] { input.globeView.unlit = !input.globeView.unlit; };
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

    int exitCode = 0;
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
            if (input.menuOpen || input.globeOpen || !simThread.active()) {
                ui.handleEvent(ev, pixelScale);
            }
        }

        if (!simThread.active()) {
            if (auto loaded = loader.takeIfReady()) {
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
                simThread.submit(primeCmd);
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
                simThread.submit(nextCmd);

                camIn.worldEye = step->frame->eye;
                if (startEyeOffsetM != 0.0) {
                    camIn.worldEye[1] += startEyeOffsetM;
                    step->frame->eye[1] += startEyeOffsetM;
                }
                camIn.yaw = input.yaw;
                camIn.pitch = input.pitch;
                camIn.fovDeg = currentFov;
            }
        }

        const derivean::Frame* framePtr = (step && step->frame) ? step->frame.get() : nullptr;
        const derivean::sim::SpherePlanet* planetPtr = step ? step->globe.planet.get() : nullptr;
        const std::vector<derivean::sim::StormCell>* stormsPtr = step ? &step->globe.storms : nullptr;

        derivean::render::RenderOptions rOpts{};
        rOpts.plain = input.plainShading;
        rOpts.globeMode = input.globeOpen;
        rOpts.globeView = input.globeView;
        rOpts.flashlight = input.flashlight;
        rOpts.elapsedSec = elapsedSec;
        rOpts.pixelScale = pixelScale;

        const derivean::audio::ListenerPose listener{
            framePtr ? framePtr->eye : derivean::Position{}, input.yaw, input.pitch};
        audio.update(framePtr, listener, dt, input.menuOpen || input.globeOpen);

        ui.update(framePtr, planetPtr, stormsPtr, input, renderer.diagnostics(), audio.stats(), worldSeed, smoothFps, smoothMs,
                  uint32_t(pxW), uint32_t(pxH), pixelScale);

        renderer.renderFrame(framePtr, camIn, rOpts, dt,
                             [&](SDL_GPUCommandBuffer* cmdBuf, SDL_GPUTexture* swap, uint32_t sw, uint32_t sh) {
                                 ui.render(cmdBuf, swap, sw, sh);
                             });

        if (bench.enabled() && framePtr) {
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
                bool hasFineCubes = false;
                for (const auto& lv : framePtr->cubeLevels) {
                    if (lv.level <= 2 && lv.box.has_value()) { hasFineCubes = true; break; }
                }
                worldSettled = (smokeFrames >= 45 && framePtr->voxelBox.has_value() && hasFineCubes && framePtr->pendingChunks == 0)
                            || (smokeFrames >= 420);
            } else {
                worldSettled = smokeFrames >= (screenshotPath ? 45 : 5);
            }
            if (worldSettled) {
                if (screenshotPath) {
                    // Warm up and capture crisp 1440x900 native screenshot including RmlUi overlay.
                    ui.update(framePtr, planetPtr, stormsPtr, input, renderer.diagnostics(), audio.stats(), worldSeed, smoothFps, smoothMs,
                              1440, 900, 1.0f);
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
    audio.destroy();
    ui.destroy();
    renderer.destroy();
    SDL_DestroyWindow(window);
    SDL_Quit();
    return exitCode;
}
