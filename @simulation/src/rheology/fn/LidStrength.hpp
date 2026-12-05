#pragma once

#include "petrology/constant/Crust.hpp"

#include <algorithm>
#include <array>
#include <cstdint>

namespace derivean::rheology {

// Rigid plate interior viscosity ceiling (~1.5e24 Pa s; Flesch et al. 2000; Rudi et al. 2020,
// docs/credits/planet.md). Dry cratonic strength contrast emerges from Hirth & Kohlstedt (2003).
inline constexpr double MaximumLithosphereViscosity = 1.5e24;
// Gao & Wang (2014), credits/planet.md: representative megathrust shear stress (~15 MPa)
// at plate-boundary reference strain rate (~5e-15 s^-1, ~3 cm/yr across ~200 km).
inline constexpr double MegathrustShearStressPa = 15.0e6;
inline constexpr double MegathrustRefStrainPerSec = 5.0e-15;
inline constexpr double MegathrustViscosityPaS = MegathrustShearStressPa / (2.0 * MegathrustRefStrainPerSec);
// Li & Gurnis (2024), credits/planet.md: characteristic shear-zone weakening slip (~6 km).
inline constexpr double FaultWeakeningSlipM = 6'000.0;

inline constexpr double inheritedFaultStrengthShare(double slipM) {
    return 1.0 - (1.0 - petrology::MinFaultFriction) * std::clamp(slipM / FaultWeakeningSlipM, 0.0, 1.0);
}

// Exact 3D incompressible thin-sheet Anderson (1951) faulting-regime share in [0, 1]:
// maps div/eps_II = -1/sqrt(3) (uniaxial compression, sigma_3 = sigma_v, pure thrust) -> 0.0,
// 0 (pure strike-slip, sigma_2 = sigma_v) -> 0.5, and +1/sqrt(3) (uniaxial tension,
// sigma_1 = sigma_v, pure normal faulting) -> 1.0, eliminating spurious strain-softening
// slopes inside pure normal- and thrust-faulting regimes (|div/eps_II| >= 1/sqrt(3)).
inline constexpr double andersonExtensionShare(double divergence, double strain) {
    if (!(strain > 1.0e-18)) return 0.5;
    constexpr double HalfSqrt3 = 0.86602540378443864676;
    return std::clamp(0.5 + HalfSqrt3 * (divergence / strain), 0.0, 1.0);
}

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
    double recoveryRatePerYear{}; // instantaneous grain-growth recovery rate r_h0 / x_0^4
    double equilibrium{};
    double nextDamage{};
};

// Hot 32-byte header for rigid-plate cap fast-path (2 per cache line; avoids streaming cold layer arrays on ~80% of cells).
struct LidStrengthMeta {
    float localMaxViscosity{};
    float minEtaDisl{};
    float minEtaDiff{};
    float minEtaQuartz{};
    float minYield{};
    float intactBlend{1.0f};
    uint32_t valid{0};
    uint8_t ductileLayerMask{0xFF};
    std::array<uint8_t, 3> pad{};
};
static_assert(sizeof(LidStrengthMeta) == 32);

// Cold 192-byte depth-layer viscosity and yield arrays (3 cache lines, fetched only on yielding cells):
// separates Newtonian Coble diffusion creep (n = 1; Hirth & Kohlstedt 2003), olivine dislocation creep
// (n = 3.5; Hirth & Kohlstedt 2003), wet quartzite dislocation creep (n = 4.0; Gleason & Tullis 1995),
// intact Byerlee yield, and fault-gouge friction floor (MinFaultFriction) for exact shared-stress coupling.
struct alignas(64) LidStrengthLayers {
    std::array<float, 8> etaDisl{};
    std::array<float, 8> etaDiff{};
    std::array<float, 8> etaQuartz{};
    std::array<float, 8> yieldIntact{};
    std::array<float, 8> yieldGouge{};
    std::array<float, 8> yieldPeierls{};
};
static_assert(sizeof(LidStrengthLayers) == 192);

// Combined profile convenience struct for standalone callers/tests.
struct LidStrengthProfile {
    LidStrengthMeta meta{};
    LidStrengthLayers layers{};
};

// Local strain invariant is in s⁻¹. Both outputs are averages through the lid.
// Optional cratonShare (0..1) adds dehydrated cratonic keel strength (Hirth & Kohlstedt 1996; Jordan 1978).
// Optional damage (0..1) weakens both ductile creep and brittle yield without a craton floor (Bercovici & Ricard 2014).
// Optional baseKelvin tracks local sub-lid mantle temperature (conductive geotherm capped at
// PrimordialSolidusK; values above PrimordialSolidusK encode positive sub-continental warming
// anomalies for magma-assisted rifting, Buck 2004; Bialas et al. 2010); felsicM enables
// wet quartz/feldspar lower-crustal ductile creep ("jelly sandwich"; Gleason & Tullis 1995; Burov & Watts 2006).
// Optional minMaxViscosity ensures intact lithosphere stays >= 100x stiffer than underlying mantle on cooling.
LidStrength conductiveLidStrength(double surfaceKelvin, double thicknessM, double friction, double strainPerSecond,
                                  double cratonShare = 0.0, double damage = 0.0, double baseKelvin = 1500.0,
                                  double felsicM = 0.0, double minMaxViscosity = 0.0, double extensionShare = 0.0,
                                  double inheritedFaultYieldShare = 1.0, double plumeAnomalyK = 0.0);
void prepareLidStrengthProfileInto(double surfaceKelvin, double thicknessM, double friction,
                                   LidStrengthMeta& meta, LidStrengthLayers& layers,
                                   double cratonShare = 0.0, double damage = 0.0, double baseKelvin = 1500.0,
                                   double felsicM = 0.0, double minMaxViscosity = 0.0,
                                   double inheritedFaultYieldShare = 1.0, double plumeAnomalyK = 0.0);
LidStrengthProfile prepareLidStrengthProfile(double surfaceKelvin, double thicknessM, double friction,
                                             double cratonShare = 0.0, double damage = 0.0, double baseKelvin = 1500.0,
                                             double felsicM = 0.0, double minMaxViscosity = 0.0,
                                             double inheritedFaultYieldShare = 1.0, double plumeAnomalyK = 0.0);
double lidViscosityForStrain(const LidStrengthMeta& meta, const LidStrengthLayers& layers,
                             double strainPerSecond, double extensionShare = 0.0,
                             double fabricYieldScale = 1.0);
double lidViscosityForStrain(const LidStrengthProfile& profile, double strainPerSecond,
                             double extensionShare = 0.0, double fabricYieldScale = 1.0);
// Batched lengthSquared = thickness * visc / BasalDrag over [begin, end) streaming 16 B meta first
// and fetching 64 B layers only when a column yields below its localMaxViscosity cap.
struct LidStrain;
void computeLidLengthSquaredBatch(int begin, int end, const double* cachedLid,
                                  const LidStrain* rates, const LidStrengthMeta* metas,
                                  const LidStrengthLayers* layers, double* outLengthSquared,
                                  const double* fabricYieldScale = nullptr);
// Single-pass depth-averaged plastic strain rate (s⁻¹) and plastic work rate Ψ = 2 τ_II ε̇_II^p (W/m³).
LidPlasticResponse lidPlasticResponse(const LidStrengthMeta& meta, const LidStrengthLayers& layers,
                                      double strainPerSecond, double extensionShare = 0.0,
                                      double fabricYieldScale = 1.0);
LidPlasticResponse lidPlasticResponse(const LidStrengthProfile& profile, double strainPerSecond,
                                      double extensionShare = 0.0, double fabricYieldScale = 1.0);
// Authoritative continuum Bercovici & Ricard (2014) plastic-work damage evolution over dtYears.
LidDamageEvolution lidDamageEvolution(const LidStrengthMeta& meta, const LidStrengthLayers& layers,
                                      double strainPerSecond, double extensionShare,
                                      double surfaceKelvin, double baseKelvin, double currentDamage,
                                      double dtYears, double magmaShare = 0.0,
                                      double fabricYieldScale = 1.0);
LidDamageEvolution lidDamageEvolution(const LidStrengthProfile& profile, double strainPerSecond, double extensionShare,
                                      double surfaceKelvin, double baseKelvin, double currentDamage,
                                      double dtYears, double magmaShare = 0.0,
                                      double fabricYieldScale = 1.0);
double basalLidViscosity();
double lidRootViscosity(double cratonShare = 0.0);
// Mei et al. (2010, JGR 115, B08204, Eq. 3) olivine Peierls uniaxial differential stress (Pa)
// at temperature kelvin and axial strain rate strainRatePerSec.
double peierlsUniaxialYieldPa(double kelvin, double strainRatePerSec = 1.0e-15);

// First-order damage annealing rate at the midpoint of the conductive lid.
double lidDamageRecoveryPerYear(double surfaceKelvin, double baseKelvin = 1500.0);

// Physical fractional grain-size loss w = (d_0 - d) / (d_0 - d_min) in [0, 1]
// from log-grain-size state D = ln(d_0 / d) / ln(d_0 / d_min) (Bercovici & Ricard 2014).
double grainDamageSoftening(double logDamage);

} // namespace derivean::rheology
