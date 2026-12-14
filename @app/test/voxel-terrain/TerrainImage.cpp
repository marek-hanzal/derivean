#include "voxel-terrain/TerrainImage.hpp"

#include "voxel-view/fn/VoxelView.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <format>

namespace derivean::application::test::voxelTerrain {

void require(bool condition, std::string_view reason) {
    if (!condition) {
        throw std::runtime_error(std::string(reason));
    }
}

void requireNear(double actual, double expected, double tolerance, std::string_view label) {
    if (!(std::abs(actual - expected) <= tolerance)) {
        throw std::runtime_error(
            std::format("{} | actual {:.10g}, expected {:.10g} ± {:.10g}", label, actual, expected, tolerance));
    }
}

engine::voxelView::Projection controlProjection(world::Vector3Double focusMeters, double spanMeters,
                                                double elevationRadians,
                                                std::optional<world::Vector3Double> originMeters) {
    auto view = checked(engine::voxelView::makeView(focusMeters, {0, 0, 1}));
    view = checked(engine::voxelView::orbit(view, 0, elevationRadians - view.elevationRadians));
    view = checked(engine::voxelView::zoom(view, view.spanMeters / spanMeters));
    return checked(engine::voxelView::project(view, viewport.w, viewport.h, originMeters));
}

Image draw(render::device::GraphicsDevice& graphics, const Terrain& terrain,
           const engine::voxelView::Projection& projection, const render::VoxelLighting& lighting) {
    constexpr unsigned width = viewport.x + viewport.w + 23;
    constexpr unsigned height = viewport.y + viewport.h + 27;
    return readGpuImage(graphics, width, height, {0.047f, 0.063f, 0.082f, 1}, [&](auto* commands, auto* target) {
        return render::drawVoxelTerrain(graphics, commands, target, width, height, viewport, terrain, projection,
                                        lighting);
    });
}

void saveImage(const Image& image, std::string_view name, render::device::GraphicsDevice& graphics) {
    const char* executableDirectory = SDL_GetBasePath();
    require(executableDirectory != nullptr, SDL_GetError());
    const auto directory = std::format("{}voxel-terrain", executableDirectory);
    if (!SDL_CreateDirectory(directory.c_str())) {
        throw std::runtime_error(std::format("could not create {}: {}", directory, SDL_GetError()));
    }
    const auto path = std::format("{}/{}.png", directory, name);
    if (!SDL_SavePNG(image.get(), path.c_str())) {
        throw std::runtime_error(std::format("could not save {}: {}", path, SDL_GetError()));
    }
    std::printf("[voxel-terrain] %s | %s\n", SDL_GetGPUDeviceDriver(graphics.deviceHandle()), path.c_str());
}

Color pixel(const Image& image, int column, int row) {
    std::uint8_t red = 0, green = 0, blue = 0, alpha = 0;
    if (!SDL_ReadSurfacePixel(image.get(), column, row, &red, &green, &blue, &alpha)) {
        throw std::runtime_error(std::format("could not read pixel ({}, {}): {}", column, row, SDL_GetError()));
    }
    return {red, green, blue};
}

Color pixelAt(const Image& image, const engine::voxelView::Projection& projection,
              world::Vector3Double positionMeters) {
    const auto clip = engine::voxelView::clipPosition(projection, positionMeters);
    require(std::abs(clip.coordinateX) < 1 && std::abs(clip.coordinateY) < 1, "control pixel lies outside viewport");
    const auto column = viewport.x + static_cast<int>((clip.coordinateX + 1) * 0.5 * viewport.w);
    const auto row = viewport.y + static_cast<int>((1 - clip.coordinateY) * 0.5 * viewport.h);
    return pixel(image, column, row);
}

void requireSameImage(const Image& first, const Image& second) {
    require(first->w == second->w && first->h == second->h, "control image dimensions changed");
    for (int row = 0; row < first->h; ++row) {
        const auto* left = static_cast<const std::uint8_t*>(first->pixels) + row * first->pitch;
        const auto* right = static_cast<const std::uint8_t*>(second->pixels) + row * second->pitch;
        if (std::memcmp(left, right, 3 * first->w) != 0) {
            for (int column = 0; column < first->w; ++column) {
                requireSameColor(pixel(first, column, row), pixel(second, column, row), 0,
                                 std::format("image pixel ({}, {})", column, row));
            }
        }
    }
}

void requireSameColor(Color first, Color second, int tolerance, std::string_view label) {
    for (std::size_t channel = 0; channel < first.size(); ++channel) {
        if (std::abs(first[channel] - second[channel]) > tolerance) {
            throw std::runtime_error(std::format("{} | ({}, {}, {}) differs from ({}, {}, {}) by over {} channel units",
                                                 label, first[0], first[1], first[2], second[0], second[1], second[2],
                                                 tolerance));
        }
    }
}

} // namespace derivean::application::test::voxelTerrain
