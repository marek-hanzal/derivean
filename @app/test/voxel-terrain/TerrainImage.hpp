#pragma once

#include "runner/fn/ReadGpuImage.hpp"
#include "voxel-render/fn/DrawVoxelTerrain.hpp"
#include "voxel-view/schema/Projection.hpp"

#include <array>
#include <expected>
#include <optional>
#include <stdexcept>
#include <string_view>

namespace derivean::application::test::voxelTerrain {

using Image = PresentedFrame::Surface;
using Color = std::array<int, 3>;
using Terrain = std::shared_ptr<const render::VoxelTerrain>;
inline constexpr SDL_Rect viewport{17, 11, 512, 512};

void require(bool condition, std::string_view reason);
void requireNear(double actual, double expected, double tolerance, std::string_view label);

template <typename Result> Result checked(std::expected<Result, std::string> result) {
    if (!result) {
        throw std::runtime_error(std::move(result.error()));
    }
    return std::move(*result);
}

[[nodiscard]] engine::voxelView::Projection controlProjection(
    world::Vector3Double focusMeters, double spanMeters, double elevationRadians = 0,
    std::optional<world::Vector3Double> originMeters = std::nullopt);
[[nodiscard]] Image draw(render::device::GraphicsDevice& graphics, const Terrain& terrain,
                         const engine::voxelView::Projection& projection, const render::VoxelLighting& lighting);
void saveImage(const Image& image, std::string_view name, render::device::GraphicsDevice& graphics);
[[nodiscard]] Color pixel(const Image& image, int column, int row);
[[nodiscard]] Color pixelAt(const Image& image, const engine::voxelView::Projection& projection,
                            world::Vector3Double positionMeters);
void requireSameImage(const Image& first, const Image& second);
void requireSameColor(Color first, Color second, int tolerance, std::string_view label);

} // namespace derivean::application::test::voxelTerrain
