#pragma once

#include <array>

namespace derivean::sim {

struct LidStrength {
    double viscosityPaS{};
    double plasticStrainPerSecond{};
};

struct LidPlasticResponse {
    double plasticStrainPerSecond{};
    double plasticWorkWm3{};
};

struct LidDamageEvolution {
    double plasticStrainPerSecond{};
    double plasticWorkWm3{};
    double damageRatePerYear{};
    double recoveryRatePerYear{};
    double equilibrium{};
    double nextDamage{};
};

// Precomputed depth-layer viscosity and yield profile for one column across Picard passes (80 B).
struct LidStrengthProfile {
    std::array<float, 8> eta{};
    std::array<float, 8> yield{};
    float localMaxViscosity{};
    float minEta{};
    float minYield{};
    bool valid{false};
};

// Local strain invariant is in s⁻¹. Both outputs are averages through the lid.
// Optional cratonShare (0..1) adds dehydrated cratonic keel strength (Hirth & Kohlstedt 1996; Jordan 1978).
// Optional damage (0..1) weakens both ductile creep and brittle yield without a craton floor (Bercovici & Ricard 2014).
// Optional baseKelvin tracks local sub-lid mantle temperature (capped at PrimordialSolidusK); felsicM enables
// wet quartz/feldspar lower-crustal ductile creep ("jelly sandwich"; Gleason & Tullis 1995; Burov & Watts 2006).
// Optional minMaxViscosity ensures intact lithosphere stays >= 100x stiffer than underlying mantle on cooling.
LidStrength conductiveLidStrength(double surfaceKelvin, double thicknessM, double friction, double strainPerSecond,
                                  double cratonShare = 0.0, double damage = 0.0, double baseKelvin = 1500.0,
                                  double felsicM = 0.0, double minMaxViscosity = 0.0, double extensionShare = 0.0,
                                  double inheritedFaultYieldShare = 1.0);
LidStrengthProfile prepareLidStrengthProfile(double surfaceKelvin, double thicknessM, double friction,
                                             double cratonShare = 0.0, double damage = 0.0, double baseKelvin = 1500.0,
                                             double felsicM = 0.0, double minMaxViscosity = 0.0,
                                             double inheritedFaultYieldShare = 1.0);
double lidViscosityForStrain(const LidStrengthProfile& profile, double strainPerSecond, double extensionShare = 0.0);
// Batched lengthSquared = thickness * visc / BasalDrag over [begin, end) keeping strainFactor and
// the 8-layer yield envelope fully inlined within LidStrength.cpp.
struct LidStrain;
void computeLidLengthSquaredBatch(int begin, int end, const double* cachedLid,
                                  const LidStrain* rates, const LidStrengthProfile* profiles,
                                  double* outLengthSquared);
// Single-pass depth-averaged plastic strain rate (s⁻¹) and plastic work rate Ψ = τ_y * ε̇_p (W/m³).
LidPlasticResponse lidPlasticResponse(const LidStrengthProfile& profile, double strainPerSecond, double extensionShare = 0.0);
// Authoritative Bercovici & Ricard (2014) plastic-work damage evolution over dtYears.
LidDamageEvolution lidDamageEvolution(const LidStrengthProfile& profile, double strainPerSecond, double extensionShare,
                                      double surfaceKelvin, double baseKelvin, double currentDamage,
                                      double dtYears, double magmaShare = 0.0);
double basalLidViscosity();
double lidRootViscosity(double cratonShare = 0.0);

// First-order damage annealing rate at the midpoint of the conductive lid.
double lidDamageRecoveryPerYear(double surfaceKelvin, double baseKelvin = 1500.0);

} // namespace derivean::sim
