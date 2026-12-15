#pragma once

namespace derivean::engine::camera {

// Unit quaternion mapping camera-local orthonormal axes (+X right, +Y up, +Z out toward viewer)
// into planet-fixed world coordinates (+Y North Pole, +X Prime Meridian, -Z East).
// Default represents upright framing at azimuth = 0 rad, elevation = 0 rad (+90 deg around +Y).
struct OrbitalOrientation {
    double scalarW = 0.70710678118654752440;
    double vectorX = 0.0;
    double vectorY = 0.70710678118654752440;
    double vectorZ = 0.0;

    bool operator==(const OrbitalOrientation&) const = default;
};

} // namespace derivean::engine::camera
