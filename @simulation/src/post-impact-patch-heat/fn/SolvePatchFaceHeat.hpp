#pragma once

#include "mixture-cooling/schema/MixtureEquilibrium.hpp"
#include "post-impact-patch-heat/schema/PatchFaceHeat.hpp"

#include <array>

namespace derivean::simulation::postImpact {

// One center has four side neighbors. Each side also touches two corners;
// each corner touches two sides. There are four center faces and eight side–corner faces.
[[nodiscard]] inline std::array<double, 3> patchColumnEnthalpyChanges(PatchFaceHeat faceHeat) noexcept {
    const double centerHeat = faceHeat.centerToSideJoulesPerSquareMeter;
    const double cornerHeat = 2.0 * faceHeat.sideToCornerJoulesPerSquareMeter;
    return {-4.0 * centerHeat, centerHeat - cornerHeat, cornerHeat};
}

// Implicit Fourier transfer on both face types, linearized at the trial enthalpies.
[[nodiscard]] inline PatchFaceHeat solvePatchFaceHeat(
    const std::array<mixtureCooling::MixtureEquilibrium, 3>& trial, PatchFaceHeat previousHeat,
    double faceConductanceTimesSeconds) noexcept {
    const auto previousChange = patchColumnEnthalpyChanges(previousHeat);
    const double center = faceConductanceTimesSeconds * trial[0].temperatureSlopeKelvinPerJoule;
    const double side = faceConductanceTimesSeconds * trial[1].temperatureSlopeKelvinPerJoule;
    const double corner = faceConductanceTimesSeconds * trial[2].temperatureSlopeKelvinPerJoule;
    const double centerDifference = faceConductanceTimesSeconds * (trial[0].temperatureKelvin - trial[1].temperatureKelvin) -
        center * previousChange[0] + side * previousChange[1];
    const double cornerDifference = faceConductanceTimesSeconds * (trial[1].temperatureKelvin - trial[2].temperatureKelvin) -
        side * previousChange[1] + corner * previousChange[2];
    const double centerDiagonal = 1.0 + 4.0 * center + side;
    const double cornerDiagonal = 1.0 + 2.0 * (side + corner);
    // Expand the determinant without subtracting nearly equal large terms.
    const double determinant = centerDiagonal + 2.0 * (side + corner) * (1.0 + 4.0 * center) + 2.0 * side * corner;
    return {(cornerDiagonal * centerDifference + 2.0 * side * cornerDifference) / determinant,
        (side * centerDifference + centerDiagonal * cornerDifference) / determinant};
}

} // namespace derivean::simulation::postImpact
