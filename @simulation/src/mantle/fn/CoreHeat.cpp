#include "mantle/fn/CoreHeat.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/RootFind.hpp"
#include "geometry/constant/Sphere.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>

namespace derivean::mantle {
namespace {

constexpr double PlanetSurfaceArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
constexpr double CoreCmbArea = 4.0 * std::numbers::pi * CoreRadiusM * CoreRadiusM;

// Barnes et al. (2020), Appendix K and Table 10 (credits/planet.md):
// adiabatic heat capacity M_c c_p / 0.8 = 1.25 M_c c_p, Fe latent heat 750 kJ/kg,
// and exponential core adiabat vs Lindemann iron solidus in r².
constexpr double CoreMassKgM2 = CoreMassKg / PlanetSurfaceArea;
constexpr double CoreHeatCapacityJm2K = CoreMassKgM2 * 840.0 / 0.8;
constexpr double CoreFusionJm2 = CoreMassKgM2 * 750.0e3;
constexpr double CoreAdiabatM = 6.34e6;
constexpr double IronSolidusM = 7.0e6;
constexpr double CoreGruneisen = 1.3;
constexpr double CentralSolidusK = 5600.0;
constexpr double IronSlopeM2 = 2.0 * (1.0 - 1.0 / (3.0 * CoreGruneisen)) / (IronSolidusM * IronSolidusM);
constexpr double AdiabaticSlopeM2 = 1.0 / (CoreAdiabatM * CoreAdiabatM);
constexpr double PhaseSpan = (IronSlopeM2 - AdiabaticSlopeM2) * CoreRadiusM * CoreRadiusM;
const double PhaseOnsetKelvin = CentralSolidusK * core::exact::exp(-AdiabaticSlopeM2 * CoreRadiusM * CoreRadiusM);
const double MantleBaseKelvinPerPotential =
    core::exact::exp(petrology::SilicateExpansion * physics::Gravity * MantleShellDepthM / petrology::SilicateHeatCapacity);

// Lower-mantle bridgmanite CMB boundary-layer conductance per planet surface area
// (Lay et al. 2008; Mitrovica & Forte 2004; Tackley 2012; Ohta et al. 2012; Nimmo 2015).
double cmbConductanceWm2K(double boundaryKelvin, double mantleBaseKelvin) {
    const double absDt = std::abs(boundaryKelvin - mantleBaseKelvin);
    if (absDt < 1.0e-6) return 0.0;
    const double tBl = std::max(1200.0, 0.5 * (mantleBaseKelvin + boundaryKelvin));
    const double etaCmb = 3.2e21 * core::approx::exp((200'000.0 / 8.314462618) * (1.0 / tBl - 1.0 / 3250.0));
    constexpr double KappaLm = 2.0e-6; // m²/s lower-mantle thermal diffusivity (Ohta et al. 2012)
    constexpr double RaCritCmb = 1000.0;
    constexpr double RhoLm = 5500.0;
    constexpr double GravityCmb = 10.6;
    constexpr double AlphaLm = 1.0e-5;
    constexpr double CondLm = 10.0;    // W/(m K) lower-mantle thermal conductivity
    const double delta = std::clamp(
        core::approx::cbrt(KappaLm * etaCmb * RaCritCmb / (RhoLm * GravityCmb * AlphaLm * absDt)),
        40'000.0, 1.5e6);
    return (CondLm / delta) * (CoreCmbArea / PlanetSurfaceArea);
}

} // namespace

double innerCoreRadiusM(double boundaryKelvin) {
    if (!std::isfinite(boundaryKelvin) || boundaryKelvin >= PhaseOnsetKelvin) return 0.0;
    if (boundaryKelvin <= 0.0) return CoreRadiusM;
    // The core adiabat and iron solidus are both exponential in r²; their
    // intersection moves continuously as the core exchanges heat.
    const double squared = std::clamp((-core::exact::log(boundaryKelvin / PhaseOnsetKelvin)) / PhaseSpan, 0.0, 1.0);
    return CoreRadiusM * std::sqrt(squared);
}

double coreEnthalpyJm2(double boundaryKelvin) {
    const double solid = innerCoreRadiusM(boundaryKelvin) / CoreRadiusM;
    // Uniform effective density keeps fully solid mass equal to the liquid
    // reservoir's mass; the liquid phase defines the latent-heat datum.
    return CoreHeatCapacityJm2K * boundaryKelvin - CoreFusionJm2 * solid * solid * solid;
}

double cmbHeatFluxSurfaceWm2(double boundaryKelvin, double mantlePotentialKelvin) {
    const double baseKelvin = MantleBaseKelvinPerPotential * mantlePotentialKelvin;
    return cmbConductanceWm2K(boundaryKelvin, baseKelvin) * (boundaryKelvin - baseKelvin);
}

CoreHeatExchange exchangeCoreHeat(double boundaryKelvin, double mantlePotentialKelvin, double seconds) {
    if (!(boundaryKelvin > 0.0 && mantlePotentialKelvin > 0.0 && seconds > 0.0) ||
        !std::isfinite(boundaryKelvin) || !std::isfinite(mantlePotentialKelvin) || !std::isfinite(seconds))
        return {boundaryKelvin, 0.0};
    const double baseKelvin = MantleBaseKelvinPerPotential * mantlePotentialKelvin;
    const double conductance = cmbConductanceWm2K(boundaryKelvin, baseKelvin);
    if (!(conductance > 0.0)) return {boundaryKelvin, 0.0};
    const double conductanceTime = seconds * conductance;
    const double coreBefore = coreEnthalpyJm2(boundaryKelvin);
    const double mantleBefore = mantleEnthalpyJm2(mantlePotentialKelvin);
    const double low = std::min(boundaryKelvin, baseKelvin);
    const double high = std::max(boundaryKelvin, baseKelvin);
    if (high - low <= 1.0e-12) return {boundaryKelvin, 0.0};

    // Solve both endpoint temperatures simultaneously against one conserved transfer
    // with the step's bridgmanite CMB conductance held fixed over the thermal substep.
    // residual(T) = paid(T) - conductanceTime * (T - baseAfter(T)) is strictly decreasing.
    const auto residual = [&](double kelvin) {
        const double paid = coreBefore - coreEnthalpyJm2(kelvin);
        const double baseAfter = MantleBaseKelvinPerPotential * mantlePotentialFromEnthalpy(mantleBefore + paid);
        return paid - conductanceTime * (kelvin - baseAfter);
    };
    const double fLow = residual(low);
    const double fHigh = residual(high);
    const double next = (fLow >= 0.0 && fHigh <= 0.0)
        ? core::illinoisRoot(low, high, fLow, fHigh, residual, 60, 1.0e-12)
        : std::midpoint(low, high);
    return {next, coreBefore - coreEnthalpyJm2(next)};
}

} // namespace derivean::mantle
