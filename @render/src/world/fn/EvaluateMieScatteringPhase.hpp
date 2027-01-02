#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::render::world {

// Exact C++23 mirror of @render/shader/world/MieScatteringPhase.slang implementing the Jendersie & d'Eon (SIGGRAPH
// 2023) Henyey-Greenstein + Draine analytical Mie scattering phase approximation for water droplets in [5, 50] um.
// References: Jendersie & d'Eon (2023); Draine (2003); Henyey & Greenstein (1941) (docs/credits.md).
struct JendersieDeonMiePhaseParameters {
    double henyeyGreensteinAsymmetry = 0.0;
    double draineAsymmetry = 0.0;
    double draineShapeParameter = 0.0;
    double draineWeight = 0.0;
};

[[nodiscard]] inline double evaluateDraineScatteringPhase(double cosineScatteringAngle, double asymmetryFactor,
                                                          double draineShapeParameter) noexcept {
    constexpr double inverseFourPi = 1.0 / (4.0 * std::numbers::pi);
    const double clampedCosine = std::clamp(cosineScatteringAngle, -1.0, 1.0);
    const double clampedAsymmetry = std::clamp(asymmetryFactor, -0.999, 0.999);
    const double clampedShape = std::max(draineShapeParameter, 0.0);
    const double asymmetrySquared = clampedAsymmetry * clampedAsymmetry;
    const double denominator = std::max(1.0 + asymmetrySquared - 2.0 * clampedAsymmetry * clampedCosine, 1.0e-12);
    const double henyeyGreensteinCore =
        (1.0 - asymmetrySquared) * inverseFourPi / (denominator * std::sqrt(denominator));
    const double draineNormalization = 1.0 + clampedShape * (1.0 + 2.0 * asymmetrySquared) / 3.0;
    const double draineAnisotropy = (1.0 + clampedShape * clampedCosine * clampedCosine) / draineNormalization;
    return henyeyGreensteinCore * draineAnisotropy;
}

[[nodiscard]] inline JendersieDeonMiePhaseParameters resolveJendersieDeonMiePhaseParameters(
    double dropletDiameterMicrometers) noexcept {
    const double clampedDiameter = std::clamp(dropletDiameterMicrometers, 5.0, 50.0);
    return JendersieDeonMiePhaseParameters{
        .henyeyGreensteinAsymmetry = std::exp(-0.0990567 / (clampedDiameter - 1.67154)),
        .draineAsymmetry = std::clamp(std::exp(-2.20679 / (clampedDiameter + 3.91029)) - 0.428934, -0.95, 0.95),
        .draineShapeParameter = std::max(std::exp(3.62489 - 8.29288 / (clampedDiameter + 5.52825)), 0.0),
        .draineWeight = std::clamp(std::exp(-0.599085 / (clampedDiameter - 0.641583)) - 0.665888, 0.0, 1.0),
    };
}

[[nodiscard]] inline double evaluateJendersieDeonMiePhase(double cosineScatteringAngle,
                                                          double dropletDiameterMicrometers) noexcept {
    const JendersieDeonMiePhaseParameters parameters =
        resolveJendersieDeonMiePhaseParameters(dropletDiameterMicrometers);
    const double henyeyGreensteinLobe =
        evaluateDraineScatteringPhase(cosineScatteringAngle, parameters.henyeyGreensteinAsymmetry, 0.0);
    const double draineLobe = evaluateDraineScatteringPhase(cosineScatteringAngle, parameters.draineAsymmetry,
                                                            parameters.draineShapeParameter);
    return (1.0 - parameters.draineWeight) * henyeyGreensteinLobe + parameters.draineWeight * draineLobe;
}

[[nodiscard]] inline double evaluateRegularizedJendersieDeonMiePhase(double cosineScatteringAngle,
                                                                     double dropletDiameterMicrometers,
                                                                     double maximumForwardAsymmetry) noexcept {
    const JendersieDeonMiePhaseParameters parameters =
        resolveJendersieDeonMiePhaseParameters(dropletDiameterMicrometers);
    const double effectiveForwardAsymmetry =
        std::min(parameters.henyeyGreensteinAsymmetry, std::clamp(maximumForwardAsymmetry, 0.0, 0.92));
    const double henyeyGreensteinLobe =
        evaluateDraineScatteringPhase(cosineScatteringAngle, effectiveForwardAsymmetry, 0.0);
    const double draineLobe = evaluateDraineScatteringPhase(cosineScatteringAngle, parameters.draineAsymmetry,
                                                            parameters.draineShapeParameter);
    return (1.0 - parameters.draineWeight) * henyeyGreensteinLobe + parameters.draineWeight * draineLobe;
}

} // namespace derivean::render::world
