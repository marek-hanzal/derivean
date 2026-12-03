#pragma once

#include <span>

namespace derivean::petrology {

// Wen et al. (2021), credits/planet.md. Axial strain rate uses
// differential stress in MPa and an activation energy in J/mol.
inline constexpr double FelsicStressExponent = 4.2;
inline constexpr double FelsicLabPrefactor = 3.981071705534969e-5; // 10^(-4.4)
inline constexpr double FelsicActivationJMol = 260'000.0;

struct FelsicFaceSection {
    double widthM{}, thicknessM{}, leftKelvin{}, rightKelvin{};
};

// All sections have the same head and relaxation. The shares span matches
// the sections and receives the fraction of total flow carried by each.
double advanceFelsicFaceM3(double pressureDifferencePa, double pressureDropPaPerM3, double distanceM,
                           std::span<const FelsicFaceSection> sections, double seconds, std::span<double> shares);

// Positive Δp moves rock left to right. The supplied positive pressure drop
// per m³ comes from changing the two column heights. The caller owns the
// common supported thickness and limits the result to available rock.
double advanceFelsicFaceM3(double pressureDifferencePa, double pressureDropPaPerM3,
                           double widthM, double distanceM, double thicknessM,
                           double leftKelvin, double rightKelvin, double seconds);

} // namespace derivean::petrology
