#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"

namespace derivean::application::ui {

struct OrbitalOverlaySelector {
    const char* elementIdentifier;
    engine::camera::OrbitalDiagnosticOverlayMode overlayMode;
    const char* buttonLabel;
    const char* legendTitle;
    bool halfWidth = false;
};

} // namespace derivean::application::ui
