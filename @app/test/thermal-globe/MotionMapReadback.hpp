#pragma once

#include "OffscreenGpuReadbackTarget.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "thermal-globe/PreviewSpaceSkyFixture.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::motionMap {

inline constexpr unsigned width = 800;
inline constexpr unsigned height = 600;
inline constexpr float aspect = static_cast<float>(width) / height;

inline bool nearColor(const OffscreenGpuReadbackTarget& target, const std::uint8_t* pixels, unsigned column,
                      unsigned row, glm::vec3 expected) {
    const auto color = target.readRgb(pixels, column, row);
    // Allow one step of UNORM rounding and partial coverage of a stroke.
    return std::abs(color[0] - 255.f * expected.r) < 12.f && std::abs(color[1] - 255.f * expected.g) < 12.f &&
           std::abs(color[2] - 255.f * expected.b) < 12.f;
}

inline bool checkArrow(const OffscreenGpuReadbackTarget& target, const std::uint8_t* pixels, int expectedLength,
                       bool north) {
    // At 800x600 the first glyph is 26 px to the right and above the center.
    // Count the white shaft and the wings on either side, away from grid lines.
    int length = 0;
    int tail = 0;
    int tip = 0;
    for (int along = -15; along < 15; ++along) {
        bool shaft = false;
        for (int across = -5; across < 5; ++across) {
            const auto color =
                target.readRgb(pixels, 426 + (north ? across : along), north ? 273 - along : 274 + across);
            if (*std::ranges::min_element(color) > 155) {
                if (across == 0 || across == -1) {
                    shaft = true;
                } else if (along < 0) {
                    ++tail;
                } else {
                    ++tip;
                }
            }
        }
        length += shaft;
    }
    // A subpixel stroke can straddle two columns at each end.
    if (std::abs(length - expectedLength) > 2 || (expectedLength && tip <= tail + 3)) {
        std::fprintf(stderr, "%s arrow shaft %d px expected %d ± 2, wing counts tail %d tip %d\n",
                     north ? "North" : "East", length, expectedLength, tail, tip);
        return false;
    }
    return true;
}

class MotionMapReadback {
  public:
    [[nodiscard]] bool initialize(const render::device::GraphicsDevice& graphicsDevice) {
        device = graphicsDevice.deviceHandle();
        pipeline = render::world::acquireThermalGlobePipeline(graphicsDevice);
        return pipeline && sky.initialize(graphicsDevice) && buffers.initialize(graphicsDevice) &&
               target.initialize(graphicsDevice, width, height);
    }

    bool draw(const engine::camera::CameraState& camera, const render::world::PlanetSurfaceMap& map,
              engine::camera::OrbitalDiagnosticOverlayMode mode, bool showGrid, const auto& check) {
        auto* commands = SDL_AcquireGPUCommandBuffer(device);
        if (!commands) {
            return false;
        }
        if (!drawThermalGlobe(commands, target.colorTexture(), pipeline, sky, buffers, camera, aspect,
                              map.grid->planetRadiusMeters, layout, {}, &map, mode, showGrid) ||
            !target.recordDownload(commands)) {
            SDL_CancelGPUCommandBuffer(commands);
            buffers.finishSubmission(false);
            return false;
        }
        bool submitted = false;
        const bool finished = target.submitAndWait(commands, &milliseconds, &submitted);
        buffers.finishSubmission(submitted);
        const auto* pixels = finished ? target.mapPixels() : nullptr;
        if (!pixels) {
            return false;
        }
        const bool verified = check(pixels);
        target.unmapPixels();
        return verified;
    }

    OffscreenGpuReadbackTarget target;
    double milliseconds{};

  private:
    SDL_GPUDevice* device{};
    SDL_GPUGraphicsPipeline* pipeline{};
    render::world::SpaceSkyTextures sky;
    render::world::ThermalGlobeStorageBuffers buffers;
    const render::world::SpaceSkyLayout layout = buildPreviewSpaceSkyLayout();
};

} // namespace derivean::application::test::motionMap
