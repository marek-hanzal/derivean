#pragma once

namespace derivean::world {

// Reach measures swept area per metre of edge. Cover and thickness measure
// spherical volume per square metre on the reference sphere, not radial depth.
struct UnderthrustSection {
    double edgeLengthMeters{};
    double reachMeters{};
    double radiusMeters{};
    double entryCoverMeters{};
    double equivalentThicknessMeters{};
    double surfaceRadiusMeters{};
    double referenceRadiusMeters{};
    double baseRadiusMeters{};
};

} // namespace derivean::world
