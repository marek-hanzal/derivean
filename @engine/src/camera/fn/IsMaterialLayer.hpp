#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"

namespace derivean::engine::camera {

[[nodiscard]] constexpr bool isMaterialLayer(OrbitalDiagnosticOverlayMode mode) noexcept {
    using Mode = OrbitalDiagnosticOverlayMode;
    return mode == Mode::SpecificInternalEnergy || mode == Mode::Pressure || mode == Mode::PressureAnomaly ||
           mode == Mode::FlowSpeed || mode == Mode::Density || mode == Mode::AdvectedMass;
}

} // namespace derivean::engine::camera
