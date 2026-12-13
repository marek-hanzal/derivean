#pragma once

#include "lava-routing/schema/LavaFace.hpp"
#include "lava-transport/schema/LavaPulse.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::planet {

// Each face scales the reference width and station distance. Heights are in metres.
// The returned mobile depth stays in the source at the end of the pulse.
[[nodiscard]] std::optional<double> routeLava(const LavaPulse& pulse, std::span<LavaFace> faces, double bedMeters,
                                              double mobileMeters, double distanceMeters,
                                              double faceWidthOverAreaPerMeter) noexcept;

} // namespace derivean::simulation::planet
