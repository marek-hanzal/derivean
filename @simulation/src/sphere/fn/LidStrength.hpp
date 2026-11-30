#pragma once

namespace derivean::sim {

struct LidStrength {
    double viscosityPaS{};
    double plasticStrainPerSecond{};
};

// Local strain invariant is in s⁻¹. Both outputs are averages through the lid.
// Optional cratonShare (0..1) adds dehydrated cratonic keel strength (Hirth & Kohlstedt 1996; Jordan 1978).
// Optional damage (0..1) weakens both ductile creep and brittle yield without double-counting (Bercovici & Ricard 2014).
LidStrength conductiveLidStrength(double surfaceKelvin, double thicknessM, double friction, double strainPerSecond,
                                  double cratonShare = 0.0, double damage = 0.0);
double basalLidViscosity();

// First-order damage annealing rate at the midpoint of the conductive lid.
double lidDamageRecoveryPerYear(double surfaceKelvin);

} // namespace derivean::sim
