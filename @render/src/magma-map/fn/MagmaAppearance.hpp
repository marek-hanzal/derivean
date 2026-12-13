#pragma once

#include "mantle-flow/schema/MantleFlow.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <algorithm>

namespace derivean::render::world {

inline constexpr glm::vec3 inactiveMagmaColor{0.085f, 0.10f, 0.135f};
inline constexpr glm::vec3 intrudedMagmaColor{0.64f, 0.39f, 0.90f};

// Keep exact counts until the path has been chosen. Two distinct transfers
// can round to the same number of kilograms in the display.
[[nodiscard]] inline bool preferMagmaPath(const simulation::planet::MagmaPath& candidate,
                                          const simulation::planet::MagmaPath& current) noexcept {
    const auto& first = candidate.transfer;
    const auto& second = current.transfer;
    if (first.delivered.mass != second.delivered.mass) {
        return first.delivered.mass > second.delivered.mass;
    }
    if (first.extracted.mass != second.extracted.mass) {
        return first.extracted.mass > second.extracted.mass;
    }
    return candidate.markerIndex < current.markerIndex;
}

[[nodiscard]] inline double maximumDeliveredMagmaKilograms(const simulation::planet::MantleFlow& flow) noexcept {
    ::derivean::world::QuantityCount peak{};
    for (const auto& path : flow.magmaPaths) {
        peak = std::max(peak, path.transfer.delivered.mass);
    }
    return ::derivean::world::massKilograms({.mass = peak});
}

[[nodiscard]] inline glm::vec3 magmaColor(const simulation::planet::MagmaPath& path,
                                          double maximumDeliveredKilograms) noexcept {
    if (path.transfer.extracted.mass == 0) {
        return inactiveMagmaColor;
    }
    if (path.transfer.delivered.mass == 0) {
        return intrudedMagmaColor;
    }
    const double delivered = ::derivean::world::massKilograms({.mass = path.transfer.delivered.mass});
    return surfaceMapColor(delivered / maximumDeliveredKilograms, engine::camera::OrbitalDiagnosticOverlayMode::Magma);
}

} // namespace derivean::render::world
