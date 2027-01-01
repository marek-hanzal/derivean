#pragma once

#include <string>

namespace derivean::engine::surfaceInspection {

// Dense 4-column RML-escaped overlay markup shared by @app and @sandbox (zero duplicated UI formatting).
struct SurfaceInspectionOverlayContent {
    std::string headerSummary;
    std::string pinLabel;
    std::string locationAndMeshMarkup;
    std::string mesoAndArchetypeMarkup;
    std::string materialAndStateMarkup;
    std::string catalogAndReproMarkup;
    std::string footerReproText;
};

} // namespace derivean::engine::surfaceInspection
