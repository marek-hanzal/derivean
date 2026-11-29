// Cohesive native SDL3 + SDL_GPU + SDL_Audio + RmlUi desktop entry point, async planet loader, and main loop (~353 lines).
#include "game/type/Game.hpp"
#include "input/type/InputState.hpp"
#include "service/AudioEngine.hpp"
#include "service/WorldRenderer.hpp"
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
#include <random>
#include <string>
#include <string_view>
#include <thread>

namespace {

struct AsyncWorldLoader {
    std::mutex mu;
    std::unique_ptr<derivean::Game> built;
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
            try {
                derivean::PlanetOptions opts{};
                opts.seed = seed;
                opts.age = 4.6e9;
                auto g = std::make_unique<derivean::Game>(opts);
                {
                    std::lock_guard<std::mutex> lock(mu);
                    built = std::move(g);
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

    std::unique_ptr<derivean::Game> takeIfReady() {
        if (!ready.load()) return nullptr;
        std::lock_guard<std::mutex> lock(mu);
        ready.store(false);
        return std::move(built);
    }
};

} // namespace

int main(int argc, char** argv) {
    uint64_t worldSeed = 42;
    bool smokeExit = false;
    const char* screenshotPath = nullptr;
    double jumpHours = 0.0;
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
    for (int i = 1; i < argc; ++i) {
        const std::string_view arg(argv[i]);
        if (arg == "--smoke") smokeExit = true;
        else if (arg == "--seed" && i + 1 < argc) worldSeed = std::strtoull(argv[++i], nullptr, 10);
        else if (arg == "--screenshot" && i + 1 < argc) { screenshotPath = argv[++i]; smokeExit = true; }
        else if (arg == "--jump-hours" && i + 1 < argc) jumpHours = std::strtod(argv[++i], nullptr);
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
    input.queuedTimeJump = jumpHours * 3600.0;
    std::unique_ptr<derivean::Game> game;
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
        game.reset();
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
        SDL_Event ev;
        while (SDL_PollEvent(&ev)) {
            if (ev.type == SDL_EVENT_QUIT) {
                input.quitRequested = true;
                continue;
            }
            if (game) {
                derivean::app::handleInputEvent(input, ev, window);
            }
            if (input.menuOpen || input.globeOpen || !game) {
                ui.handleEvent(ev, pixelScale);
            }
        }

        if (!game) {
            if (auto loaded = loader.takeIfReady()) {
                game = std::move(loaded);
                renderer.setPlanet(game->nature.sphere);
                const auto& u = game->anchor.up;
                input.globeView.yaw = float(std::atan2(u.y, u.x));
                input.globeView.pitch = std::clamp(float(std::asin(std::clamp(u.z, -1.0, 1.0))), -1.48f, 1.48f);
                if (!smokeExit && !input.globeOpen && !input.menuOpen) {
                    SDL_SetWindowRelativeMouseMode(window, true);
                }
            }
        }
        if (game && input.globeCentreRequested) {
            const auto& u = game->anchor.up;
            input.globeView.yaw = float(std::atan2(u.y, u.x));
            input.globeView.pitch = std::clamp(float(std::asin(std::clamp(u.z, -1.0, 1.0))), -1.48f, 1.48f);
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

        std::unique_ptr<derivean::Frame> frame;
        derivean::render::CameraInput camIn{};
        if (game) {
            const derivean::Command cmd = derivean::app::buildEngineCommand(input, double(dt), game->flying);
            frame = std::make_unique<derivean::Frame>(derivean::advance(*game, cmd));
            derivean::app::syncInputBasis(input, frame->sphere);
            camIn.worldEye = frame->eye;
            if (startEyeOffsetM != 0.0) {
                camIn.worldEye[1] += startEyeOffsetM;
                frame->eye[1] += startEyeOffsetM;
            }
            camIn.yaw = input.yaw;
            camIn.pitch = input.pitch;
            camIn.fovDeg = currentFov;
        }

        derivean::render::RenderOptions rOpts{};
        rOpts.plain = input.plainShading;
        rOpts.globeMode = input.globeOpen;
        rOpts.globeView = input.globeView;
        rOpts.flashlight = input.flashlight;
        rOpts.elapsedSec = elapsedSec;
        rOpts.pixelScale = pixelScale;

        const derivean::audio::ListenerPose listener{
            frame ? frame->eye : derivean::Position{}, input.yaw, input.pitch};
        audio.update(frame.get(), listener, dt, input.menuOpen || input.globeOpen);

        const derivean::sim::SphereWorld* swPtr = game ? &game->nature.sphere : nullptr;
        ui.update(frame.get(), swPtr, input, renderer.diagnostics(), audio.stats(), worldSeed, smoothFps, smoothMs,
                  uint32_t(pxW), uint32_t(pxH), pixelScale);

        renderer.renderFrame(frame.get(), camIn, rOpts, dt,
                             [&](SDL_GPUCommandBuffer* cmdBuf, SDL_GPUTexture* swap, uint32_t sw, uint32_t sh) {
                                 ui.render(cmdBuf, swap, sw, sh);
                             });

        if (smokeExit && game) {
            ++smokeFrames;
            bool worldSettled = true;
            if (screenshotPath && !input.globeOpen && !input.menuOpen && frame) {
                bool hasFineCubes = false;
                for (const auto& lv : frame->cubeLevels) {
                    if (lv.level <= 2 && lv.box.has_value()) { hasFineCubes = true; break; }
                }
                worldSettled = (smokeFrames >= 45 && frame->voxelBox.has_value() && hasFineCubes && frame->pendingChunks == 0)
                            || (smokeFrames >= 420);
            } else {
                worldSettled = smokeFrames >= (screenshotPath ? 45 : 5);
            }
            if (worldSettled) {
                if (screenshotPath) {
                    // Warm up and capture crisp 1440x900 native screenshot including RmlUi overlay.
                    ui.update(frame.get(), swPtr, input, renderer.diagnostics(), audio.stats(), worldSeed, smoothFps, smoothMs,
                              1440, 900, 1.0f);
                    const bool saved = renderer.captureFramePng(
                        screenshotPath, 1440, 900, frame.get(), camIn, rOpts, dt,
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

    audio.destroy();
    ui.destroy();
    renderer.destroy();
    SDL_DestroyWindow(window);
    SDL_Quit();
    return exitCode;
}
