#pragma once

#include <array>

namespace derivean::sim {

struct LidStrength {
    double viscosityPaS{};
    double plasticStrainPerSecond{};
};

// Precomputed depth-layer viscosity and yield profile for one column across Picard passes.
struct LidStrengthProfile {
    std::array<double, 8> eta{};
    std::array<double, 8> yield{};
    double localMaxViscosity{};
    bool valid{false};
};

// Local strain invariant is in s⁻¹. Both outputs are averages through the lid.
// Optional cratonShare (0..1) adds dehydrated cratonic keel strength (Hirth & Kohlstedt 1996; Jordan 1978).
// Optional damage (0..1) weakens both ductile creep and brittle yield without double-counting (Bercovici & Ricard 2014).
LidStrength conductiveLidStrength(double surfaceKelvin, double thicknessM, double friction, double strainPerSecond,
                                  double cratonShare = 0.0, double damage = 0.0);
LidStrengthProfile prepareLidStrengthProfile(double surfaceKelvin, double thicknessM, double friction,
                                             double cratonShare = 0.0, double damage = 0.0);
double lidViscosityForStrain(const LidStrengthProfile& profile, double strainPerSecond);
double lidPlasticStrainForStrain(const LidStrengthProfile& profile, double strainPerSecond);
double basalLidViscosity();
double lidRootViscosity(double cratonShare = 0.0);

// First-order damage annealing rate at the midpoint of the conductive lid.
double lidDamageRecoveryPerYear(double surfaceKelvin);

} // namespace derivean::sim
