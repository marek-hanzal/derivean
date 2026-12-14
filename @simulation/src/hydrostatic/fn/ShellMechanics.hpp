#pragma once
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include <numbers>

namespace derivean::simulation::hydrostatic {
inline constexpr double sphereVolumeFactor = 4 * std::numbers::pi / 3;

// Exact integral of G m(r) density / r² through a uniform shell. See docs/hydrostatic.md.
// Derive thickness from volume so that subtracting nearby rounded radii cannot erase it.
[[nodiscard]] inline double pressureRisePascals(double innerRadiusMeters, double outerRadiusMeters,
                                                double interiorMassKilograms, double shellVolumeCubicMeters,
                                                double densityKilogramsPerCubicMeter) {
    const double ratio = innerRadiusMeters / outerRadiusMeters;
    const double thicknessMeters = shellVolumeCubicMeters / (sphereVolumeFactor * outerRadiusMeters *
                                                             outerRadiusMeters * (1 + ratio + ratio * ratio));
    const double interior = innerRadiusMeters == 0 ? 0 : interiorMassKilograms / innerRadiusMeters / outerRadiusMeters;
    const double self = sphereVolumeFactor * densityKilogramsPerCubicMeter * thicknessMeters * (0.5 + ratio);
    return gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * densityKilogramsPerCubicMeter *
           thicknessMeters * (interior + self);
}

// Assemble from the center out. Each pair enters -G m(r) dm / r once, including pairs in the same shell.
[[nodiscard]] inline double shellEnergyJoules(double innerRadiusMeters, double outerRadiusMeters,
                                              double interiorMassKilograms, double shellMassKilograms) {
    const double ratio = innerRadiusMeters / outerRadiusMeters;
    const double denominator = 1 + ratio + ratio * ratio;
    const double interior = interiorMassKilograms * (1 + ratio) / 2;
    const double self = shellMassKilograms * (2 + ratio * (4 + ratio * (6 + 3 * ratio))) / (10 * denominator);
    return -3 * gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * shellMassKilograms /
           outerRadiusMeters * ((interior + self) / denominator);
}
} // namespace derivean::simulation::hydrostatic
