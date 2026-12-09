#pragma once

#include <glm/vec3.hpp>

namespace derivean::render::world {

[[nodiscard]] glm::vec3 computeSurfaceEmissionRadiance(double temperatureKelvin) noexcept;

} // namespace derivean::render::world
