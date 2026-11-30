#pragma once

namespace derivean::sim {

struct LidStrength {
    double viscosityPaS{};
    double plasticStrainPerSecond{};
};

// Local strain invariant is in s⁻¹. Both outputs are averages through the lid.
LidStrength conductiveLidStrength(double surfaceKelvin, double thicknessM, double friction, double strainPerSecond);
double basalLidViscosity();

// First-order damage annealing rate at the midpoint of the conductive lid.
double lidDamageRecoveryPerYear(double surfaceKelvin);

} // namespace derivean::sim
