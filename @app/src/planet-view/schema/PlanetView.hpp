#pragma once
#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"

#include <cstddef>
#include <optional>

namespace derivean::application {

struct PlanetView {
    bool mapOpen;
    bool flat;
    engine::camera::OrbitalDiagnosticOverlayMode layer;
    bool grid;
    double depthMeters;
    bool hudVisible;
    std::optional<std::size_t> inspectorPage;
};

} // namespace derivean::application
