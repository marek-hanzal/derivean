#pragma once
#include "planet-view/fn/PlanetView.hpp"

namespace derivean::engine::planetView {
[[nodiscard]] std::expected<Camera, std::string> makeCamera(const Source& source, const View& view, double aspectRatio);
[[nodiscard]] Ray cameraRay(const Camera& camera, double horizontal, double vertical);
[[nodiscard]] world::Vector3Double imagePosition(const Camera& camera, double horizontal, double vertical);
} // namespace derivean::engine::planetView
