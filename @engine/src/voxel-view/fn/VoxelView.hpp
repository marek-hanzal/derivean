#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "voxel-view/schema/Projection.hpp"
#include "voxel-view/schema/Selection.hpp"
#include "voxel-view/schema/View.hpp"
#include <expected>
#include <optional>
#include <string>

namespace derivean::engine::planetView {
struct Selection;
struct Source;
} // namespace derivean::engine::planetView

namespace derivean::engine::voxelCollision {
class CollisionSnapshot;
}

namespace derivean::engine::voxelView {
inline constexpr double minimumSpanMeters = 0.25;
inline constexpr double maximumSpanMeters = 4;
inline constexpr double depthMeters = 4;

// Resolve the globe or occupied section selection on S09's authoritative snapshot.
[[nodiscard]] std::expected<View, std::string> makeView(const planetView::Source& source,
                                                        const planetView::Selection& selection);
[[nodiscard]] std::expected<View, std::string> makeView(world::Vector3Double surfaceMeters,
                                                        world::Vector3Double outwardDirection);
[[nodiscard]] std::expected<View, std::string> orbit(const View& view, double azimuthDeltaRadians,
                                                     double elevationDeltaRadians);
// A factor above one magnifies the image. Positive pan moves the focus right or up.
[[nodiscard]] std::expected<View, std::string> zoom(const View& view, double magnification);
[[nodiscard]] std::expected<View, std::string> pan(const View& view, double rightMeters, double upMeters);

[[nodiscard]] std::expected<Projection, std::string> project(
    const View& view, std::uint32_t widthPixels, std::uint32_t heightPixels,
    std::optional<world::Vector3Double> originMeters = std::nullopt);
// Clip +Y is up. Clip depth is 0 at the near plane and 1 at the far plane.
[[nodiscard]] world::Vector3Double clipPosition(const Projection& projection, world::Vector3Double positionMeters);
[[nodiscard]] world::Vector3Double clipRelativePosition(const Projection& projection,
                                                        world::Vector3Double positionRelativeMeters);
// Top-left origin. Pass normalized coordinates in [0,1] or a viewport-local integer pixel.
[[nodiscard]] std::expected<Ray, std::string> cameraRay(const Projection& projection, double horizontal,
                                                        double vertical);
[[nodiscard]] std::expected<Ray, std::string> pixelRay(const Projection& projection, std::uint32_t column,
                                                       std::uint32_t row);
// Use the collision snapshot published with the rendered geometry. A null snapshot is unavailable.
[[nodiscard]] Selection pick(const Ray& ray, const voxelCollision::CollisionSnapshot* collision);
// Retain all cells meeting this box and inspect their neighbors to classify exposed faces.
[[nodiscard]] world::SpaceBox visibleBounds(const Projection& projection);
} // namespace derivean::engine::voxelView
