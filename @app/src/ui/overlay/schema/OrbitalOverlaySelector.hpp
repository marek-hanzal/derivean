#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"

namespace derivean::application::ui {

struct OrbitalOverlaySelector {
    const char* elementIdentifier;
    engine::camera::OrbitalDiagnosticOverlayMode overlayMode;
};

} // namespace derivean::application::ui
