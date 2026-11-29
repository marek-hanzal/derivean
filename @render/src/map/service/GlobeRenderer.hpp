#pragma once

#include "game/type/Frame.hpp"
#include "gpu/type/GpuContext.hpp"
#include "sphere/type/SphereWorld.hpp"

#include <glm/glm.hpp>

#include <optional>

namespace derivean::render {

struct GlobeView {
    float yaw{0.0f};      // longitude orbit angle (rad)
    float pitch{0.35f};   // latitude orbit angle (rad)
    float distance{2.85f};// distance from planet center in planet radii (1.35..5.0)
};

// Analytic ray-traced 3D Orbital Globe renderer with live weather clouds, day/night terminator, and click-to-teleport.
class GlobeRenderer {
public:
    bool init(GpuContext& gpu);
    void reset();
    void destroy(SDL_GPUDevice* device);

    // Bakes a 512x256 equirectangular planet relief/biome/ocean texture directly from `@simulation::SpherePlanet`.
    void bakePlanet(SDL_GPUDevice* device, const derivean::sim::SpherePlanet& planet);

    // Uploads live equirectangular global weather/cloud atlas when `@engine` updates it.
    void syncWeather(SDL_GPUDevice* device, const derivean::GlobalWeatherMap& weather);

    // Raycasts a normalized screen click [0..1] onto the unit ECEF planet sphere for instant click-to-teleport.
    [[nodiscard]] static std::optional<derivean::sim::Vec3> raycast(float normX, float normY, float aspect, const GlobeView& view);

    void draw(SDL_GPUCommandBuffer* cmd, SDL_GPUTexture* swapchain, const GpuContext& gpu,
              SDL_GPUTexture* sharedMilkyWay, const derivean::Frame& frame,
              const GlobeView& view, float aspect, float elapsedSec);

private:
    SDL_GPUGraphicsPipeline* pipeline_{};
    SDL_GPUTexture* planetAtlas_{};
    SDL_GPUTexture* weatherAtlas_{};
    bool hasWeather_{};
};

} // namespace derivean::render
