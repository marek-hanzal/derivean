#include "mantle/fn/SilicateThermal.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/ApproxErf.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>

namespace derivean::mantle {
namespace {

constexpr double Diffusivity = petrology::SilicateConductivity / (petrology::SilicateDensity * petrology::SilicateHeatCapacity);

double smooth01(double x) {
    const double t = std::clamp(x, 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

struct MantleBin {
    double mass; // kg per m² of outer surface
    double adiabat;
    double solidus; // reduced to zero-pressure potential temperature
    double liquidus;
};

const auto MantleBins = [] {
    std::array<MantleBin, 24> bins;
    const double dz = MantleShellDepthM / bins.size();
    for (size_t i = 0; i < bins.size(); ++i) {
        const double x = double(i) * dz;
        const double z = x + 0.5 * dz;
        const double outer = 1.0 - x / geometry::PlanetRadius;
        const double inner = 1.0 - (x + dz) / geometry::PlanetRadius;
        // PREM depth-averaged mantle density (Dziewonski & Anderson 1981, credits/planet.md):
        // upper mantle ~3380 kg/m³, transition zone (410-660 km) ~3850 kg/m³, lower mantle
        // (660-2900 km) compressing linearly from 4380 to 5560 kg/m³ (~4.01e24 kg total mass).
        const double density = z < 410'000.0 ? UpperMantleDensity
            : z < 660'000.0 ? 3850.0
            : std::lerp(4380.0, 5560.0, (z - 660'000.0) / (MantleShellDepthM - 660'000.0));
        const double mass = density * dz * (outer * outer + outer * inner + inner * inner) / 3.0;
        const double adiabat = core::exact::exp(petrology::SilicateExpansion * physics::Gravity * z / petrology::SilicateHeatCapacity);
        // Abe (1997) linear pressure-depth approximation, Nikolaou et al. (2019) Eq. A6.
        bins[i] = {mass, adiabat, (petrology::PrimordialSolidusK + petrology::SilicateSolidusDepthSlope * z) / adiabat,
                   (petrology::PrimordialLiquidusK + 4560.0 * z / 3.0e6) / adiabat};
    }
    return bins;
}();

struct MantleKnot {
    double kelvin;
    double enthalpy;
    double meltMass;
};

const auto EnthalpyCurve = [] {
    // At each depth the melt fraction is linear between solidus and liquidus.
    // Tabulating just those breakpoints makes the enthalpy invertible without a nested solve.
    std::array<MantleKnot, 2 * MantleBins.size() + 2> curve{};
    for (size_t i = 0; i < MantleBins.size(); ++i) {
        curve[2 * i + 1].kelvin = MantleBins[i].solidus;
        curve[2 * i + 2].kelvin = MantleBins[i].liquidus;
    }
    curve.back().kelvin = 10'000.0;
    std::ranges::sort(curve, {}, &MantleKnot::kelvin);
    for (auto& [kelvin, enthalpy, meltMass] : curve) {
        for (const auto [mass, adiabat, solidus, liquidus] : MantleBins) {
            const double melt = std::clamp((kelvin - solidus) / (liquidus - solidus), 0.0, 1.0);
            enthalpy += mass * (petrology::SilicateHeatCapacity * adiabat * kelvin + petrology::SilicateFusionJkg * melt);
            meltMass += mass * melt;
        }
    }
    return curve;
}();

double lookupMantle(double value, double MantleKnot::*axis, double MantleKnot::*field) {
    const auto above = std::ranges::upper_bound(EnthalpyCurve, value, {}, axis);
    const auto high = std::clamp(above, EnthalpyCurve.begin() + 1, EnthalpyCurve.end() - 1);
    const auto& a = *(high - 1);
    const auto& b = *high;
    return std::lerp(a.*field, b.*field, (value - a.*axis) / (b.*axis - a.*axis));
}

double mantleSolidLogViscosity(double potentialKelvin) {
    const double invT = 1.0 / std::max(500.0, potentialKelvin);
    // Whole-mantle effective convective viscosity (~1.5e21 Pa s at Tp = 1600 K,
    // bridging ~1e21 Pa s upper mantle and ~1e22 Pa s lower mantle; Mitrovica &
    // Forte 2004; Turcotte & Schubert 2014, §6.21; Korenaga 2013).
    static const double referenceLogViscosity = core::exact::log(BulkMantleRefViscosity);
    return referenceLogViscosity + (MantleActivationEnergyJmol / physics::MolarGasConstant) * (invT - 1.0 / ReferenceMantleKelvin);
}

// Costa, Caricchi & Bagdassarov (2009), Eqs. 3–6 & Table 1 (basaltic/silicate mush):
// phi_* = 1 - CriticalMeltFraction = 0.65, delta = 7.0, gamma = 5.0, xi = 0.0005, B = 2.5.
constexpr double CostaPhiStar = 1.0 - CriticalMeltFraction; // 0.65
constexpr double CostaXi = 0.0005;
constexpr double CostaEinsteinB = 2.5;

double costaOneMinusF(double crystal) {
    // sqrt(pi) / 2 = 0.88622692545275801365
    constexpr double HalfSqrtPi = 0.88622692545275801365;
    const double vp = std::max(0.0, crystal) / CostaPhiStar;
    const double vp2 = vp * vp;
    const double vpGamma = vp2 * vp2 * vp; // exact vp^5 for CostaGamma = 5.0
    const double z = (HalfSqrtPi / (1.0 - CostaXi)) * vp * (1.0 + vpGamma);
    return std::max(CostaXi, CostaXi + (1.0 - CostaXi) * core::approx::erfc(z));
}

// Normalized Costa et al. (2009) crystal-framework lock-up weight:
// 0 in a fully liquid magma ocean (phi = 0), crossing ~0.58 at phi = phi_* = 0.65
// (CriticalMeltFraction = 0.35; Monteux et al. 2016), and saturating at 1.0 once the
// touching crystal skeleton locks up into solid-state creep.
double solidFrameworkWeight(double potentialKelvin) {
    static const double logXi = core::exact::log(CostaXi);
    const double crystal = 1.0 - shallowMeltFraction(potentialKelvin);
    const double oneMinusF = costaOneMinusF(crystal);
    return std::clamp(core::exact::log(oneMinusF) / logXi, 0.0, 1.0);
}

double effectiveMantleLogViscosity(double potentialKelvin) {
    const double solidLog = mantleSolidLogViscosity(potentialKelvin);
    const double melt = shallowMeltFraction(potentialKelvin);
    if (melt <= 0.05) return solidLog;
    // Silicate liquid viscosity ~0.1-1 Pa·s (Karki & Stixrude 2010; Lebrun et al. 2013)
    // stiffened by exact Costa, Caricchi & Bagdassarov (2009) Eq. 3 suspension relative
    // viscosity eta_r = (1 + vp^delta) / (1 - F)^(B * phi_*), joining solid-state creep
    // across the same Costa framework lock-up weight.
    const double crystal = 1.0 - melt;
    const double vp = crystal / CostaPhiStar;
    const double vp2 = vp * vp;
    const double vpDelta = vp2 * vp2 * vp2 * vp; // exact vp^7 for CostaDelta = 7.0
    const double oneMinusF = costaOneMinusF(crystal);
    const double liquidLog = core::approx::log(0.1) + 4600.0 / std::max(1200.0, potentialKelvin) - 4600.0 / 3000.0;
    const double costaLogEtaR = core::approx::log1p(vpDelta) - (CostaEinsteinB * CostaPhiStar) * core::approx::log(oneMinusF);
    const double suspLog = liquidLog + costaLogEtaR;
    const double wSolid = solidFrameworkWeight(potentialKelvin);
    return std::lerp(suspLog, solidLog, wSolid);
}

double mantleNusselt(double potentialKelvin, double surfaceKelvin, double mobileShare) {
    const double deltaK = std::max(0.0, potentialKelvin - surfaceKelvin);
    if (!(deltaK > 0.0)) return 1.0;
    constexpr double RayleighFactor = petrology::SilicateDensity * physics::Gravity * petrology::SilicateExpansion
        * MantleShellDepthM * MantleShellDepthM * MantleShellDepthM / Diffusivity;
    const double logVisc = effectiveMantleLogViscosity(potentialKelvin);
    const double rayleigh = RayleighFactor * deltaK / core::approx::exp(logVisc);
    const double wSolid = solidFrameworkWeight(potentialKelvin);
    // Turbulent magma-ocean convection uses Nu = 0.089 Ra^(1/3) (Priestley 1959; Solomatov 2007),
    // smoothly joining solid mobile-lid scaling Nu = 0.20 Ra^(1/3) (Turcotte & Schubert 2014, §6.21).
    const double mobPrefactor = std::lerp(0.089, 0.20, wSolid);
    const double nuMobile = std::max(1.0, mobPrefactor * core::approx::cbrt(rayleigh));

    const double mob = std::clamp(mobileShare, 0.0, 1.0);
    const double effMob = std::lerp(1.0, mob, smooth01((wSolid - 0.90) / 0.10));
    if (effMob >= 1.0) return nuMobile;

    // Exact stagnant-lid convection scaling (Solomatov 1995, Eq. 29):
    // Nu = 0.50 * theta^(-4/3) * Ra^(1/3) using the actual mantle activation energy E_a
    // and Frank-Kamenetskii parameter theta = E_a * DeltaT / (R * T_i^2).
    const double tp = std::max(500.0, potentialKelvin);
    const double theta = std::max(1.0, (MantleActivationEnergyJmol / (physics::MolarGasConstant * tp * tp)) * deltaK);
    const double nuStagnant = std::min(nuMobile,
        std::max(1.0, (0.50 / (theta * core::approx::cbrt(theta))) * core::approx::cbrt(rayleigh)));
    return std::lerp(nuStagnant, nuMobile, effMob);
}

// Solid-state mobile-lid Nusselt number using solid creep viscosity alone (Turcotte & Schubert 2014 §6.21;
// Foley & Bercovici 2014 §3.1), decoupling coherent solid-mantle velocity from liquid/mush heat transport.
double solidMantleNusselt(double potentialKelvin, double surfaceKelvin) {
    const double deltaK = std::max(0.0, potentialKelvin - surfaceKelvin);
    if (!(deltaK > 0.0)) return 1.0;
    constexpr double RayleighFactor = petrology::SilicateDensity * physics::Gravity * petrology::SilicateExpansion
        * MantleShellDepthM * MantleShellDepthM * MantleShellDepthM / Diffusivity;
    const double rayleigh = RayleighFactor * deltaK / core::approx::exp(mantleSolidLogViscosity(potentialKelvin));
    return std::max(1.0, 0.20 * core::approx::cbrt(rayleigh));
}

} // namespace

double shallowMeltFraction(double potentialKelvin) {
    constexpr size_t ShallowMantleBins = 2;
    double mass = 0.0, meltMass = 0.0;
    for (size_t i = 0; i < ShallowMantleBins; ++i) {
        const auto& bin = MantleBins[i];
        const double f = std::clamp((potentialKelvin - bin.solidus) / (bin.liquidus - bin.solidus), 0.0, 1.0);
        mass += bin.mass;
        meltMass += bin.mass * f;
    }
    return mass > 0.0 ? meltMass / mass : 0.0;
}

double mantleSolidFraction(double potentialKelvin) {
    return solidFrameworkWeight(potentialKelvin);
}

double mantleBoundaryDepth(double potentialKelvin, double surfaceKelvin, double mobileShare) {
    return MantleShellDepthM / mantleNusselt(potentialKelvin, surfaceKelvin, mobileShare);
}

double mantleConvectionSpeed(double potentialKelvin, double surfaceKelvin) {
    // Coherent solid-framework motion scales with the solid-state Rayleigh number
    // (U ∝ Ra_solid^(2/3) ≡ Nu_solid²; Foley & Bercovici 2014 §3.1; Turcotte & Schubert 2014 §6.21),
    // weighted by Costa et al. (2009) crystal-skeleton lock-up so mush-viscosity heat transport
    // never inflates solid-state advection or eddy diffusion across magma-ocean solidification.
    const double solidWeight = solidFrameworkWeight(potentialKelvin);
    if (solidWeight <= 1.0e-6) return 0.0;
    constexpr double ReferenceSurfaceKelvin = 288.0;
    static const double referenceNu = solidMantleNusselt(ReferenceMantleKelvin, ReferenceSurfaceKelvin);
    const double nu = solidMantleNusselt(potentialKelvin, surfaceKelvin);
    return solidWeight * ReferenceMantleSpeedMPerYear * (nu * nu - 1.0) / (referenceNu * referenceNu - 1.0);
}

double mantleSolidViscosityRatio(double potentialKelvin) {
    return core::approx::exp(mantleSolidLogViscosity(potentialKelvin) - mantleSolidLogViscosity(ReferenceMantleKelvin));
}

double mantleEnthalpyJm2(double potentialKelvin) {
    return lookupMantle(potentialKelvin, &MantleKnot::kelvin, &MantleKnot::enthalpy);
}

double mantlePotentialFromEnthalpy(double enthalpyJm2) {
    return lookupMantle(enthalpyJm2, &MantleKnot::enthalpy, &MantleKnot::kelvin);
}

double mantleMeltMassKgM2(double potentialKelvin) {
    return lookupMantle(potentialKelvin, &MantleKnot::kelvin, &MantleKnot::meltMass);
}

double mantleSolidMassKgM2(double potentialKelvin) {
    static const double mass = std::accumulate(MantleBins.begin(), MantleBins.end(), 0.0,
        [](double sum, const MantleBin& bin) { return sum + bin.mass; });
    return std::max(0.0, mass - mantleMeltMassKgM2(potentialKelvin));
}

} // namespace derivean::mantle
