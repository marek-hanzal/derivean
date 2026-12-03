#include "petrology/fn/CrustHydration.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include <algorithm>

namespace derivean::petrology {
namespace {

// Alt et al. (1996), Site 504, and Violay et al. (2012), credits/planet.md.
// The reduced column represents the connected extrusive and sheeted-dike
// section. It admits hydration through the cool part of that section.
constexpr double NearSurfacePermeability = 2.0e-14; // m², Becker & Fisher (2000)
constexpr double ColdWaterViscosity = 1.0e-3;       // Pa s, effective inlet resistance
constexpr double WaterExpansion = 4.0e-4;          // K⁻¹, representative liquid buoyancy

} // namespace

CrustHydration crustHydration(double contactPressurePa, double surfaceKelvin, double basalKelvin,
                              double basaltThicknessM, double wettedYears, double areaM2) {
    if (basaltThicknessM <= 0.0 || areaM2 <= 0.0 || surfaceKelvin >= HydrothermalKelvin ||
        radiation::waterPhaseAt(surfaceKelvin, contactPressurePa).liquidShare <= 0.0) return {};

    const double gradient = std::max(0.0, basalKelvin - surfaceKelvin) / basaltThicknessM;
    double depth = std::min(basaltThicknessM, CrustHydrationDepthM);
    if (gradient > 0.0) depth = std::min(depth, (HydrothermalKelvin - surfaceKelvin) / gradient);
    if (depth <= 0.0) return {};

    const double capacityKgM2 = BasaltDensity * HydratedBasaltWaterFraction * depth;
    // The harmonic mean of k(z) = k₀/(1 + (z/1km)³). Round the exponent of
    // the crustal permeability-depth law from Ingebritsen & Manning (1999)
    // to a cubic for the representative upper column.
    const double depthKm = depth / 1000.0;
    const double permeability = NearSurfacePermeability / (1.0 + 0.25 * depthKm * depthKm * depthKm);
    const double buoyantHeadGradient = physics::LiquidEquivalentDensity * physics::Gravity * WaterExpansion * gradient * depth;
    const double darcyFlux = permeability * buoyantHeadGradient / ColdWaterViscosity;
    const double circulatedKgM2 = physics::LiquidEquivalentDensity * darcyFlux * std::max(0.0, wettedYears) * astronomy::JulianYear;
    // The instantaneous uptake rate is the circulating water mass rate times
    // the fraction of hydrated mineral sites still available.
    const double reacted = -core::approx::expm1(-circulatedKgM2 / capacityKgM2);
    return {capacityKgM2 * areaM2, reacted};
}

} // namespace derivean::petrology
