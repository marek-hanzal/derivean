#pragma once

#include "geometry/constant/Sphere.hpp"
#include "mantle/constant/Mantle.hpp"
#include "petrology/constant/Crust.hpp"

#include <array>

namespace derivean::mantle {

inline constexpr int StokesMaxDegree = 128; // maximum supported by SpectralBasis
inline constexpr double StokesInnerRadius = (geometry::PlanetRadius - MantleShellDepthM) / geometry::PlanetRadius;
inline constexpr double StokesViscosityInterface = (geometry::PlanetRadius - MantleUpperLayerDepthM) / geometry::PlanetRadius;
inline constexpr double StokesChannelBase = (geometry::PlanetRadius - petrology::AsthenosphereShearDepthM) / geometry::PlanetRadius;
inline constexpr double StokesLowerViscosityRatio = 20.0; // Hager (1984); Bunge et al. (1996); Mitrovica & Forte (2004)
// Radial thermal-buoyancy weighting derived from compressed lower-mantle bridgmanite thermal
// expansivity (alpha_lower = 1.0e-5 K^-1; Chopelas & Boehler 1992; Katsura et al. 2010; CoreHeat.cpp)
// relative to upper-mantle olivine thermal expansivity (alpha_upper = 3.0e-5 K^-1; Parsons & Sclater 1977;
// LithosphereExpansion). The 660 km / 2240 km depth-weighted mean is 1.455e-5 K^-1 ≈ SilicateExpansion.
inline constexpr double StokesLowerThermalExpansion = 1.0e-5;
inline constexpr double StokesWholeBuoyancyWeight = StokesLowerThermalExpansion / petrology::LithosphereExpansion;
inline constexpr double StokesUpperBuoyancyWeight = 1.0 - StokesWholeBuoyancyWeight;
// Exact column integral ∫_a^1 f_b(x) dx = (2/3) * (w_whole*(1 - a) + w_upper*(1 - x_i))
// for the two parabolic buoyancy shells in buoyancyProfile(x).
inline constexpr double StokesBuoyancyColumnIntegral =
    StokesWholeBuoyancyWeight * (2.0 / 3.0) * (1.0 - StokesInnerRadius)
  + StokesUpperBuoyancyWeight * (2.0 / 3.0) * (1.0 - StokesViscosityInterface);
static_assert(0.0 < StokesInnerRadius && StokesInnerRadius < StokesViscosityInterface
              && StokesViscosityInterface < StokesChannelBase && StokesChannelBase < 1.0);

struct StokesRadialSample {
    double value{};
    double slope{};
    double curvature{};
    double jerk{};
};

struct StokesForcingTerm {
    double baseRadius{};
    double weightScale{};
};

struct StokesLayerForcing {
    StokesForcingTerm first{};
    StokesForcingTerm second{};
};

StokesRadialSample stokesPowerSample(double x, double exponent, double reference);
StokesRadialSample stokesParticularModeSample(double x, double eigenvalue, double baseRadius, double weightScale);
StokesRadialSample evaluateStokesLayerForcing(const StokesLayerForcing& forcing, double x, double eigenvalue);
std::array<double, 8> solveStokesTwoLayerCoefficients(int degree, double viscRatio, double interfaceRadius,
                                                      const StokesLayerForcing& layer1, const StokesLayerForcing& layer2);
double evaluateStokesTopNormalStress(int degree, double interfaceRadius, const std::array<double, 8>& c,
                                     const StokesLayerForcing& layer2);

} // namespace derivean::mantle
