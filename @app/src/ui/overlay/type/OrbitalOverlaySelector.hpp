#pragma once

#include "camera/type/OrbitalDiagnosticOverlayMode.hpp"

namespace derivean::application::ui {

struct OrbitalOverlaySelector {
    const char* elementIdentifier;
    engine::camera::OrbitalDiagnosticOverlayMode overlayMode;
};

} // namespace derivean::application::ui
