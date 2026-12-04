#pragma once

#include "game/type/Frame.hpp"
#include "planet/type/GlobeMesh.hpp"
#include "gpu/type/GpuContext.hpp"
#include "planet/type/World.hpp"

#include <glm/glm.hpp>

#include <cstdint>
#include <optional>

namespace derivean::render {

struct GlobeView {
    float yaw{0.0f};      // longitude orbit angle (rad)
    float pitch{0.35f};   // latitude orbit angle (rad)
    float distance{2.85f};// distance from planet center in planet radii (1.18..5.5)
    int lens{0};          // 0=Natural, 1=Sub-Sea/Elev, 2=Slope/Mtns, 3=Holes/Ridges, 4=Climate, 5=Crust/Plates, 6=Weather/Radar, 7=Ocean/Ice
    bool showPlates{false};
    bool showWeatherPins{true};
    bool showScale{true};
    bool showGrid{true};
    bool unlit{false};
    bool flatMap{false};      // false = 3D orbital globe, true = 2:1 equirectangular flat strip map
    float flatCenterLon{0.0f};// central meridian (rad, [-pi, pi]) in flat map mode
    float flatCenterLat{0.0f};// vertical center latitude (rad) in flat map mode
    float flatZoom{1.0f};     // zoom factor (1.0..8.0) in flat map mode
};

struct GlobeScreenPin {
    float normX{};
    float normY{};
    bool visible{};
};

// 1:1 3D Orbital Globe renderer: 8K NASA Gaia Milky Way backdrop + relief-displaced icosahedral planet mesh
// with all 8 analytical lenses, live 2-half stacked weather/radar/LIC wind atlas, ocean/ice LIC, plates & OVATION aurora.
class GlobeRenderer {
public:
    static constexpr float kTanHalfFov = 0.46630766f; // ~50 deg orbital FOV (shared by drag & geodesic scale bar)

    bool init(GpuContext& gpu);
    void reset(SDL_GPUDevice* device);
    void destroy(SDL_GPUDevice* device);

    // Builds and uploads the 2x-subdivided ~55 km relief-displaced icosahedral mesh directly from `World`.
    void bakePlanet(SDL_GPUDevice* device, const derivean::planet::World& world);

    // Uploads a pre-built `GlobeMeshData` (baked off-thread during world load) with zero main-thread CPU cost.
    void uploadPlanetMesh(SDL_GPUDevice* device, const derivean::planet::GlobeMeshData& mesh);
    [[nodiscard]] bool hasMesh() const noexcept { return indexCount_ > 0; }

    // Uploads live 2-half stacked GlobalWeatherMap atlas in-place into `copy` (reusing GPU texture & staging buffer).
    void syncWeather(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, const derivean::GlobalWeatherMap& weather);

    // Computes NDC half-extents (scaleX, scaleY) of the 2:1 equirectangular flat map for the current aspect & zoom.
    [[nodiscard]] static glm::vec2 flatMapScale(float aspect, const GlobeView& view);

    // Raycasts normalized screen coordinates [0..1] onto the unit ECEF planet sphere (works in both 3D globe & flat map modes).
    [[nodiscard]] static std::optional<derivean::geometry::Vec3> raycast(float normX, float normY, float aspect, const GlobeView& view);

    // Projects a unit ECEF point on the planet onto normalized screen coordinates [0..1] (culls far hemisphere on 3D globe).
    [[nodiscard]] static GlobeScreenPin project(const derivean::geometry::Vec3& unitEcef, float aspect, const GlobeView& view);

    void draw(SDL_GPUCommandBuffer* cmd, SDL_GPUTexture* swapchain, const GpuContext& gpu,
              SDL_GPUTexture* sharedMilkyWay, const derivean::Frame* frame,
              const GlobeView& view, float aspect, float elapsedSec);

private:
    SDL_GPUGraphicsPipeline* backdropPipeline_{};
    SDL_GPUGraphicsPipeline* meshPipeline_{};
    SDL_GPUGraphicsPipeline* flatMeshPipeline_{};
    SDL_GPUBuffer* vertexBuf_{};
    SDL_GPUBuffer* indexBuf_{};
    uint32_t indexCount_{};
    SDL_GPUBuffer* flatVertexBuf_{};
    SDL_GPUBuffer* flatIndexBuf_{};
    uint32_t flatIndexCount_{};

    SDL_GPUTexture* weatherAtlas_{};
    SDL_GPUTransferBuffer* weatherStaging_{};
    uint32_t weatherStagingCap_{};
    uint32_t weatherAtlasW_{};
    uint32_t weatherAtlasH_{};
    bool hasWeather_{};
    float weatherTemperatureScale_{1.0f};
    float thermalGlow_{};
    float planetRadius_{6371000.0f};
    float seaLevel_{0.0f};
};

} // namespace derivean::render
