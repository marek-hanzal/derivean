#pragma once

#include "atmosphere/service/AtmospherePass.hpp"
#include "planet/type/GlobeMesh.hpp"
#include "camera/type/Camera.hpp"
#include "cubes/service/TerrainRenderer.hpp"
#include "fx/service/OverlayRenderer.hpp"
#include "game/type/Frame.hpp"
#include "gpu/type/GpuContext.hpp"
#include "horizon/service/HorizonTerrainRenderer.hpp"
#include "map/service/GlobeRenderer.hpp"
#include "post/service/ComposePass.hpp"
#include "post/type/OcularState.hpp"
#include "sky/fn/SkyLight.hpp"
#include "sky/service/CelestialPass.hpp"
#include "sky/service/SkyRenderer.hpp"
#include "water/fn/WaveHeight.hpp"
#include "water/service/WaterFlowGpu.hpp"
#include "weather/service/StormFxPass.hpp"
#include "weather/service/VolcanicFlowPass.hpp"

#include <functional>

namespace derivean::render {

struct RenderOptions {
    bool plain{};
    bool globeMode{};
    GlobeView globeView{};
    FlashlightMode flashlight{FlashlightMode::Off};
    float elapsedSec{};
    float pixelScale{1.0f};
};

struct RenderDiagnostics {
    uint64_t terrainFaces{};
    uint64_t waterFaces{};
    uint32_t drawCalls{};
    float batchFillRatio{1.0f};
    float exposure{1.0f};
    float skyLuminance{};
    const char* gpuDriver{"unknown"};
};

// Public facade of `@render`: owns GPU context, terrain/shadow/water/sky/post passes, and yields swapchain to `@app` UI.
class WorldRenderer {
public:
    using UiDrawCallback = std::function<void(SDL_GPUCommandBuffer*, SDL_GPUTexture*, uint32_t, uint32_t)>;

    bool init(SDL_Window* window);
    void setPlanet(const derivean::planet::World& world);
    void setPlanetMesh(const derivean::planet::GlobeMeshData& mesh);
    void resetWorld();
    void destroy();

    // Renders one complete frame (world + post + UI overlay) and submits it to the swapchain.
    bool renderFrame(const derivean::Frame* frame, const CameraInput& camIn,
                     const RenderOptions& opts, float dt, const UiDrawCallback& drawUi);

    // Renders one offscreen frame (world + post + UI overlay) and saves it as a PNG for visual verification.
    bool captureFramePng(const char* pngPath, uint32_t width, uint32_t height,
                         const derivean::Frame* frame, const CameraInput& camIn,
                         const RenderOptions& opts, float dt, const UiDrawCallback& drawUi);

    [[nodiscard]] SDL_GPUDevice* device() const noexcept { return gpu_.device(); }
    [[nodiscard]] SDL_GPUTextureFormat swapchainFormat() const noexcept { return gpu_.swapchainFormat(); }
    [[nodiscard]] RenderDiagnostics diagnostics() const noexcept { return diag_; }
    [[nodiscard]] bool hasPlanetMesh() const noexcept { return globe_.hasMesh(); }

private:
    void recordScene(SDL_GPUCommandBuffer* cmd, SDL_GPUTexture* outTarget, uint32_t w, uint32_t h,
                     const derivean::Frame* frame, const CameraInput& camIn,
                     const RenderOptions& opts, float dt,
                     std::vector<SDL_GPUTransferBuffer*>& frameStaging);

    GpuContext gpu_;
    SkyRenderer sky_;
    CelestialPass celestial_;
    TerrainRenderer terrain_;
    HorizonTerrainRenderer horizon_;
    OverlayRenderer overlay_;
    AtmospherePass atmosphere_;
    StormFxPass stormFx_;
    VolcanicFlowPass volcanicFlows_;
    GlobeRenderer globe_;
    ComposePass compose_;
    WaterFlowGpu waterFlow_;

    std::array<double, 3> renderOrigin_{0.0, 0.0, 0.0};
    OcularState ocular_{};
    UnderwaterState underwater_{};
    RenderDiagnostics diag_{};
};

} // namespace derivean::render
