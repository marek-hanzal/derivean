#pragma once

#include "camera/schema/OrbitalBasis.hpp"
#include "camera/schema/OrbitalOrientation.hpp"

#include <cmath>
#include <numbers>

namespace derivean::engine::camera {

[[nodiscard]] inline OrbitalOrientation normalizeOrbitalOrientation(OrbitalOrientation orientation) noexcept {
    const double squaredMagnitude =
        orientation.scalarW * orientation.scalarW + orientation.vectorX * orientation.vectorX +
        orientation.vectorY * orientation.vectorY + orientation.vectorZ * orientation.vectorZ;
    if (!std::isfinite(squaredMagnitude) || squaredMagnitude <= 1.0e-24) {
        return OrbitalOrientation{};
    }
    const double inverseMagnitude = 1.0 / std::sqrt(squaredMagnitude);
    return OrbitalOrientation{
        .scalarW = orientation.scalarW * inverseMagnitude,
        .vectorX = orientation.vectorX * inverseMagnitude,
        .vectorY = orientation.vectorY * inverseMagnitude,
        .vectorZ = orientation.vectorZ * inverseMagnitude,
    };
}

[[nodiscard]] inline OrbitalOrientation multiplyOrbitalOrientations(OrbitalOrientation leftOrientation,
                                                                    OrbitalOrientation rightOrientation) noexcept {
    return normalizeOrbitalOrientation(OrbitalOrientation{
        .scalarW =
            leftOrientation.scalarW * rightOrientation.scalarW - leftOrientation.vectorX * rightOrientation.vectorX -
            leftOrientation.vectorY * rightOrientation.vectorY - leftOrientation.vectorZ * rightOrientation.vectorZ,
        .vectorX =
            leftOrientation.scalarW * rightOrientation.vectorX + leftOrientation.vectorX * rightOrientation.scalarW +
            leftOrientation.vectorY * rightOrientation.vectorZ - leftOrientation.vectorZ * rightOrientation.vectorY,
        .vectorY =
            leftOrientation.scalarW * rightOrientation.vectorY - leftOrientation.vectorX * rightOrientation.vectorZ +
            leftOrientation.vectorY * rightOrientation.scalarW + leftOrientation.vectorZ * rightOrientation.vectorX,
        .vectorZ =
            leftOrientation.scalarW * rightOrientation.vectorZ + leftOrientation.vectorX * rightOrientation.vectorY -
            leftOrientation.vectorY * rightOrientation.vectorX + leftOrientation.vectorZ * rightOrientation.scalarW,
    });
}

[[nodiscard]] inline OrbitalOrientation makeAxisAngleOrbitalOrientation(double axisX, double axisY, double axisZ,
                                                                        double angleRadians) noexcept {
    const double axisLength = std::sqrt(axisX * axisX + axisY * axisY + axisZ * axisZ);
    if (!(axisLength > 1.0e-12) || !std::isfinite(angleRadians)) {
        return OrbitalOrientation{1.0, 0.0, 0.0, 0.0};
    }
    const double halfAngle = 0.5 * angleRadians;
    const double scaledSine = std::sin(halfAngle) / axisLength;
    return OrbitalOrientation{
        .scalarW = std::cos(halfAngle),
        .vectorX = axisX * scaledSine,
        .vectorY = axisY * scaledSine,
        .vectorZ = axisZ * scaledSine,
    };
}

[[nodiscard]] inline OrbitalOrientation orbitalOrientationFromSpherical(double azimuthRadians,
                                                                        double elevationRadians) noexcept {
    const double safeAzimuth = std::isfinite(azimuthRadians) ? azimuthRadians : 0.0;
    const double safeElevation = std::isfinite(elevationRadians) ? elevationRadians : 0.0;
    const OrbitalOrientation azimuthRotation =
        makeAxisAngleOrbitalOrientation(0.0, 1.0, 0.0, (std::numbers::pi * 0.5) - safeAzimuth);
    const OrbitalOrientation elevationRotation = makeAxisAngleOrbitalOrientation(1.0, 0.0, 0.0, -safeElevation);
    return multiplyOrbitalOrientations(azimuthRotation, elevationRotation);
}

[[nodiscard]] inline OrbitalOrientation rotateOrbitalTrackball(OrbitalOrientation currentOrientation,
                                                               double deltaHorizontalRadians,
                                                               double deltaVerticalRadians) noexcept {
    if (!std::isfinite(deltaHorizontalRadians) || !std::isfinite(deltaVerticalRadians)) {
        return normalizeOrbitalOrientation(currentOrientation);
    }
    const double rotationAngle = std::hypot(deltaHorizontalRadians, deltaVerticalRadians);
    if (!(rotationAngle > 1.0e-12)) {
        return normalizeOrbitalOrientation(currentOrientation);
    }
    // Screen grab-and-drag (+horizontal right, +vertical down) moves the front surface in the drag direction.
    // Rotating the camera in its current orthonormal frame around local (-deltaVertical, -deltaHorizontal, 0)
    // yields unconstrained 360-degree trackball orbit across both poles without gimbal lock or inversion flips.
    const OrbitalOrientation deltaRotation =
        makeAxisAngleOrbitalOrientation(-deltaVerticalRadians, -deltaHorizontalRadians, 0.0, rotationAngle);
    return multiplyOrbitalOrientations(currentOrientation, deltaRotation);
}

[[nodiscard]] inline OrbitalBasis computeOrbitalBasis(OrbitalOrientation orientation) noexcept {
    const OrbitalOrientation unit = normalizeOrbitalOrientation(orientation);
    const double scalarW = unit.scalarW;
    const double vectorX = unit.vectorX;
    const double vectorY = unit.vectorY;
    const double vectorZ = unit.vectorZ;
    return OrbitalBasis{
        .rightDirection =
            {
                1.0 - 2.0 * (vectorY * vectorY + vectorZ * vectorZ),
                2.0 * (vectorX * vectorY + scalarW * vectorZ),
                2.0 * (vectorX * vectorZ - scalarW * vectorY),
            },
        .upDirection =
            {
                2.0 * (vectorX * vectorY - scalarW * vectorZ),
                1.0 - 2.0 * (vectorX * vectorX + vectorZ * vectorZ),
                2.0 * (vectorY * vectorZ + scalarW * vectorX),
            },
        .backDirection =
            {
                2.0 * (vectorX * vectorZ + scalarW * vectorY),
                2.0 * (vectorY * vectorZ - scalarW * vectorX),
                1.0 - 2.0 * (vectorX * vectorX + vectorY * vectorY),
            },
    };
}

} // namespace derivean::engine::camera
