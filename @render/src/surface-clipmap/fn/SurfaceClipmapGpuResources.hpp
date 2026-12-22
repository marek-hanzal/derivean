#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "surface-clipmap/fn/DispatchSurfaceClipmapBake.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Allocates the five 2D-array clipmap textures, linear repeat sampler, and cached bake compute pipelines.
// On partial failure, releases any newly created GPU handles and leaves resourcesOut zeroed.
[[nodiscard]] bool createSurfaceClipmapBakeResources(const device::GraphicsDevice& graphicsDevice,
                                                     SurfaceClipmapBakeResources& resourcesOut) noexcept;

// Releases all device-owned clipmap textures and sampler handles and clears every pointer in resources.
void releaseSurfaceClipmapBakeResources(SDL_GPUDevice* device, SurfaceClipmapBakeResources& resources) noexcept;

// Clamps non-finite or negative atmospheric shell parameters to safe defaults before GPU bake upload.
[[nodiscard]] glm::vec4 sanitizeSurfaceClipmapAtmosphericShellParameters(
    const glm::vec4& atmosphericShellParameters) noexcept;

// Returns true when celestial illumination vectors or atmospheric transmittance parameters shifted beyond threshold.
[[nodiscard]] bool didSurfaceClipmapLightingStateChange(
    bool hasBakedLighting, const glm::vec4& previousSunDirectionAndIrradiance,
    const glm::vec4& previousMoonDirectionAndIrradiance, const glm::vec4& previousAtmosphericShellParameters,
    const AtmosphericOpticalUniforms& previousAtmosphericOptics, const glm::vec4& currentSunDirectionAndIrradiance,
    const glm::vec4& currentMoonDirectionAndIrradiance, const glm::vec4& currentAtmosphericShellParameters,
    const AtmosphericOpticalUniforms& currentAtmosphericOptics) noexcept;

} // namespace derivean::render::world
