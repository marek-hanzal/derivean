#pragma once
#include "globe/schema/GlobeCache.hpp"
#include "opaque/schema/OpaqueSurface.hpp"
#include <expected>
#include <optional>
#include <string>

namespace derivean::application {
struct PlanetFrame;

// The opaque globe or section, or the background behind the local terrain pass.
[[nodiscard]] std::expected<std::optional<render::OpaqueSurface>, std::string> preparePlanetSurface(
    const PlanetFrame& frame, float density, render::GlobeCache& cache);
} // namespace derivean::application
