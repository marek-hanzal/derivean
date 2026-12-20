// Cohesive column isostasy & lithospheric GPE owner (~284 lines): exposes Airy+Pratt isostatic elevation declaration,
// coupled quartz-crust + sub-Moho olivine continental brittle/Peierls support force, Jordan isopycnic conductive-lid
// balance, depth-integrated lithospheric GPE, and consistent Kaus (2010) crustal GPE stiffness including support slope.
#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::planetColumns {

// Recomputes basalt/felsic thicknesses and exact Airy + Pratt isostatic elevation (zero solid-angle mean).
void computeColumnIsostasy(PlanetColumns& columns, core::WorkQueue* workQueue = nullptr) noexcept;

// C-infinity smooth softplus excess above a strength-supported continental plateau thickness H_eq [m]:
//   softplus(x, s) = s * log(1 + exp(x / s)), strictly smooth and >= 0 everywhere.
[[nodiscard]] inline double smoothExcessAboveThresholdMeters(double valueMeters, double thresholdMeters,
                                                             double smoothingWidthMeters) noexcept {
    const double scaled = (valueMeters - thresholdMeters) / std::max(smoothingWidthMeters, 1.0);
    if (scaled > 30.0) {
        return valueMeters - thresholdMeters;
    }
    if (scaled < -30.0) {
        return 0.0;
    }
    return smoothingWidthMeters * std::log1p(std::exp(scaled));
}

// Coupled continental conductive + radiogenic brittle upper-crust lid thickness [m] and Anderson (1905) / Byerlee
// (1978) / Molnar & Lyon-Caen (1988) integrated normal-faulting lithospheric support force F_support [N/m] down to the
// quartz brittle-ductile transition (623 K; Kohlstedt, Evans & Mackwell 1995; Jaupart & Mareschal 2003).
struct ContinentalBrittleSupport {
    double brittleCrustThicknessMeters = 0.0;
    double integratedSupportForceNewtonsPerMeter = 0.0;
};

[[nodiscard]] inline ContinentalBrittleSupport computeContinentalBrittleSupportForThickness(
    const PlanetColumns& columns, std::uint32_t columnIndex, double felsicThickness) noexcept {
    constexpr double quartzBrittleDuctileTransitionKelvin = 623.0;
    constexpr double continentalRadiogenicWattsPerCubicMeter = 0.8e-6;
    constexpr double continentalConductivityWattsPerMeterKelvin = 2.5;
    constexpr double frictionCoefficient = 0.60;
    constexpr double rockCohesionPascals = 20.0e6;
    constexpr double felsicDensity = referenceFelsicDensityKilogramsPerCubicMeter;

    const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
    if (!(felsicThickness > 1.0) || surfaceTemperature >= quartzBrittleDuctileTransitionKelvin) {
        return {};
    }

    // Full Jordan (1978) / Jaupart & Mareschal (2003) cratonic tectosphere thermal depth H_L + H_keel protects mature
    // Archean cratons from thermal softening even when oceanic upper-mantle potential temperatures reach 1800-1900 K.
    const double thermalLidMeters = std::max(
        columns.lithosphereThicknessMeters[columnIndex] + columns.cratonicKeelThicknessMeters[columnIndex], 1000.0);
    const double mantleContrastKelvin =
        std::max(0.0, columns.mantleTemperatureKelvin[columnIndex] - surfaceTemperature);
    const double surfaceGeothermKelvinPerMeter =
        (mantleContrastKelvin / thermalLidMeters) +
        (continentalRadiogenicWattsPerCubicMeter * felsicThickness) / continentalConductivityWattsPerMeterKelvin;
    const double quadraticCoefficient =
        continentalRadiogenicWattsPerCubicMeter / (2.0 * continentalConductivityWattsPerMeterKelvin);
    const double deltaTemperature = quartzBrittleDuctileTransitionKelvin - surfaceTemperature;

    double brittleThicknessMeters = felsicThickness;
    if (surfaceGeothermKelvinPerMeter > 1.0e-9) {
        const double discriminant = surfaceGeothermKelvinPerMeter * surfaceGeothermKelvinPerMeter -
                                    4.0 * quadraticCoefficient * deltaTemperature;
        if (discriminant > 0.0) {
            // Numerically stable Citardauq root of a*z^2 - g_0*z + deltaT = 0.
            brittleThicknessMeters =
                (2.0 * deltaTemperature) / (surfaceGeothermKelvinPerMeter + std::sqrt(discriminant));
        }
    }
    brittleThicknessMeters = std::clamp(brittleThicknessMeters, 0.0, felsicThickness);

    const double inverseHypotenuse = 1.0 / std::sqrt(1.0 + frictionCoefficient * frictionCoefficient);
    const double sineFriction = frictionCoefficient * inverseHypotenuse;
    const double cosineFriction = inverseHypotenuse;
    const double cohesionInterceptPascals = (2.0 * rockCohesionPascals * cosineFriction) / (1.0 + sineFriction);
    const double normalFaultFactor = (2.0 * sineFriction) / (1.0 + sineFriction);
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.0);
    const double supportForce =
        cohesionInterceptPascals * brittleThicknessMeters +
        0.5 * normalFaultFactor * felsicDensity * gravity * brittleThicknessMeters * brittleThicknessMeters;
    return ContinentalBrittleSupport{
        .brittleCrustThicknessMeters = brittleThicknessMeters,
        .integratedSupportForceNewtonsPerMeter = supportForce,
    };
}

[[nodiscard]] inline ContinentalBrittleSupport computeContinentalBrittleSupport(const PlanetColumns& columns,
                                                                                std::uint32_t columnIndex) noexcept {
    return computeContinentalBrittleSupportForThickness(columns, columnIndex,
                                                        columns.felsicThicknessMeters[columnIndex]);
}

// Total integrated continental lithospheric normal-faulting support force F_lith [N/m] combining the upper-crust
// quartz brittle lid (623 K BDT; Molnar & Lyon-Caen 1988) with the cold dry sub-Moho cratonic olivine lid down to the
// 973 K olivine brittle-ductile transition capped by the 300 MPa Peierls plasticity limit (Kohlstedt, Evans & Mackwell
// 1995; Burov & Diament 1995). Cold mature 30-40 km cratons remain intact at passive margins without oozing into
// abyssal oceans, while hot thickened 50-60 km orogens (T_Moho > 973 K) lose sub-Moho support and collapse naturally.
[[nodiscard]] inline double computeContinentalLithosphereSupportForThicknesses(const PlanetColumns& columns,
                                                                               std::uint32_t columnIndex,
                                                                               double basaltThickness,
                                                                               double felsicThickness) noexcept {
    constexpr double olivineBrittleDuctileTransitionKelvin = 973.0;
    constexpr double continentalRadiogenicWattsPerCubicMeter = 0.8e-6;
    constexpr double continentalConductivityWattsPerMeterKelvin = 2.5;
    constexpr double mantlePeierlsYieldLimitPascals = 300.0e6;
    constexpr double normalFaultStressFactor = 0.6794; // 2*sin(atan(0.6)) / (1 + sin(atan(0.6)))

    const double keelThickness = columns.cratonicKeelThicknessMeters[columnIndex];
    if (!(felsicThickness > 1.0) && !(keelThickness > 1.0)) {
        return 0.0;
    }
    const auto crustSupport = computeContinentalBrittleSupportForThickness(columns, columnIndex, felsicThickness);
    double totalSupportForce = crustSupport.integratedSupportForceNewtonsPerMeter;

    const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
    const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
    const double thermalLidMeters = std::max(columns.lithosphereThicknessMeters[columnIndex] + keelThickness, 1000.0);
    const double mantleContrastKelvin = std::max(0.0, mantleTemperature - surfaceTemperature);
    const double mantleGeothermKelvinPerMeter = mantleContrastKelvin / thermalLidMeters;
    const double mohoDepthMeters = felsicThickness + basaltThickness;
    const double mohoFraction = std::clamp(mohoDepthMeters / thermalLidMeters, 0.0, 1.0);
    const double radiogenicHeatingKelvin =
        (continentalRadiogenicWattsPerCubicMeter * felsicThickness * felsicThickness) /
        (2.0 * continentalConductivityWattsPerMeterKelvin);
    const double mohoTemperatureKelvin =
        std::min(mantleTemperature, surfaceTemperature + mohoFraction * mantleContrastKelvin + radiogenicHeatingKelvin);

    if (mohoTemperatureKelvin < olivineBrittleDuctileTransitionKelvin && mantleGeothermKelvinPerMeter > 1.0e-9 &&
        thermalLidMeters > mohoDepthMeters) {
        const double subMohoStrongThicknessMeters =
            std::clamp((olivineBrittleDuctileTransitionKelvin - mohoTemperatureKelvin) / mantleGeothermKelvinPerMeter,
                       0.0, thermalLidMeters - mohoDepthMeters);
        const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.0);
        const double midpointDepthMeters = mohoDepthMeters + 0.5 * subMohoStrongThicknessMeters;
        const double byerleeNormalStressPascals =
            normalFaultStressFactor * referenceMantleDensityKilogramsPerCubicMeter * gravity * midpointDepthMeters;
        const double effectiveMantleYieldPascals = std::min(byerleeNormalStressPascals, mantlePeierlsYieldLimitPascals);
        totalSupportForce += effectiveMantleYieldPascals * subMohoStrongThicknessMeters;
    }

    return totalSupportForce;
}

[[nodiscard]] inline double computeContinentalLithosphereSupportNewtonsPerMeter(const PlanetColumns& columns,
                                                                                std::uint32_t columnIndex) noexcept {
    return computeContinentalLithosphereSupportForThicknesses(
        columns, columnIndex, columns.basaltThicknessMeters[columnIndex], columns.felsicThicknessMeters[columnIndex]);
}

namespace detail {

struct ConductiveLidBalance {
    double lithosphereThicknessMeters = 0.0;
    double conductiveLidDeficitNewtonsPerMeter = 0.0;
    double netConductiveLidDeficitNewtonsPerMeter = 0.0;
    double realizedKeelNeutralizationNewtonsPerMeter = 0.0;
};

// Jordan (1978) isopycnic keel neutralization of the conductive thermal lid deficit: cancels ~97% at exact isopycnic
// equilibrium without reversing sign. Shared identically by lithospheric GPE and Kaus GPE stiffness.
[[nodiscard]] inline ConductiveLidBalance computeConductiveLidBalance(const PlanetColumns& columns,
                                                                      std::uint32_t columnIndex) noexcept {
    constexpr double mantleDensity = referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double alpha = mantleThermalExpansionCoefficientPerKelvin;
    constexpr double compensationDepth = isostaticCompensationDepthMeters;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double coolingContrast =
        std::max(0.0, columns.mantleTemperatureKelvin[columnIndex] - columns.surfaceTemperatureKelvin[columnIndex]);
    const double lithosphereThickness = std::min(columns.lithosphereThicknessMeters[columnIndex], compensationDepth);
    const double conductiveLidDeficit =
        (1.0 / 6.0) * mantleDensity * gravity * alpha * coolingContrast * lithosphereThickness * lithosphereThickness;
    const double keelDeficit = cratonicKeelDensityDeficitKilogramsPerCubicMeter;
    const double effectiveKeelDepth = std::min(columns.cratonicKeelThicknessMeters[columnIndex], lithosphereThickness);
    const double rawKeelNeutralization =
        0.5 * gravity * keelDeficit * (1.0 - keelDeficit / mantleDensity) * effectiveKeelDepth * effectiveKeelDepth;
    const double netConductiveLidDeficit =
        conductiveLidDeficit > 0.0
            ? smoothExcessAboveThresholdMeters(conductiveLidDeficit, rawKeelNeutralization, 0.05 * conductiveLidDeficit)
            : 0.0;
    return ConductiveLidBalance{
        .lithosphereThicknessMeters = lithosphereThickness,
        .conductiveLidDeficitNewtonsPerMeter = conductiveLidDeficit,
        .netConductiveLidDeficitNewtonsPerMeter = netConductiveLidDeficit,
        .realizedKeelNeutralizationNewtonsPerMeter = std::max(0.0, conductiveLidDeficit - netConductiveLidDeficit),
    };
}

[[nodiscard]] inline double computeColumnCrustalAndLidGpeNewtonsPerMeter(
    const PlanetColumns& columns, std::uint32_t columnIndex, const ConductiveLidBalance& lidBalance,
    double basaltThickness, double felsicThickness, bool supportPassiveMarginEquilibrium) noexcept {
    constexpr double mantleDensity = referenceMantleDensityKilogramsPerCubicMeter;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double basaltDeficit = mantleDensity - referenceBasaltDensityKilogramsPerCubicMeter;
    const double felsicDeficit = mantleDensity - referenceFelsicDensityKilogramsPerCubicMeter;
    const double basaltPotential =
        0.5 * gravity * basaltDeficit * (1.0 - basaltDeficit / mantleDensity) * basaltThickness * basaltThickness;
    const double felsicFactor = 0.5 * gravity * felsicDeficit * (1.0 - felsicDeficit / mantleDensity);
    const double rawFelsicPotential = felsicFactor * felsicThickness * felsicThickness;
    const double basaltFelsicCrossPotential = gravity * basaltDeficit *
                                              (referenceFelsicDensityKilogramsPerCubicMeter / mantleDensity) *
                                              basaltThickness * felsicThickness;

    const double rawCrustalFelsicPotential = rawFelsicPotential + basaltFelsicCrossPotential;
    if (!supportPassiveMarginEquilibrium) {
        return -lidBalance.netConductiveLidDeficitNewtonsPerMeter + basaltPotential + rawCrustalFelsicPotential;
    }

    constexpr double passiveMarginSupportSmoothingFraction = 0.10;
    const double rawContinentalBuoyancyExcess =
        rawCrustalFelsicPotential + lidBalance.realizedKeelNeutralizationNewtonsPerMeter;
    double effectiveContinentalPotential = 0.0;
    if (rawContinentalBuoyancyExcess > 0.0) {
        const double supportForce =
            computeContinentalLithosphereSupportForThicknesses(columns, columnIndex, basaltThickness, felsicThickness);
        const double transitionWidth = std::max(passiveMarginSupportSmoothingFraction * supportForce, 1.0);
        effectiveContinentalPotential =
            smoothExcessAboveThresholdMeters(rawContinentalBuoyancyExcess, supportForce, transitionWidth);
    }

    return -lidBalance.conductiveLidDeficitNewtonsPerMeter + basaltPotential + effectiveContinentalPotential;
}

} // namespace detail

// Exact depth-integrated lithospheric Gravitational Potential Energy U_GPE [N/m] integrated strictly across the
// lithospheric column [0, H_L] (Turcotte & Schubert 2014 Ch. 6 Eq. 6.382; Artyushkov 1973; Fleitout & Froidevaux 1982;
// Jordan 1978; Molnar & Lyon-Caen 1988; Kohlstedt et al. 1995).
// Under Jordan's (1978) Isopycnic Hypothesis, chemically depleted cratonic keels neutralize the negative conductive-lid
// thermal density excess pointwise without creating an unphysical outward explosion. When
// supportPassiveMarginEquilibrium is true (thin-viscous-sheet plate velocity solver), the full continental buoyancy
// excess relative to an old ocean basin (felsic crust + isopycnic keel neutralization) is supported internally up to
// the integrated continental lithospheric brittle/Peierls strength F_lith so passive margins do not creep outward into
// abyssal basins while pure oceanic ridge push and overthickened hot orogen collapse act at full strength.
[[nodiscard]] inline double computeColumnLithosphericGpeNewtonsPerMeter(
    const PlanetColumns& columns, std::uint32_t columnIndex, double referenceMantleTemperatureKelvin,
    bool supportPassiveMarginEquilibrium = false) noexcept {
    constexpr double mantleDensity = referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double alpha = mantleThermalExpansionCoefficientPerKelvin;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
    const auto lidBalance = detail::computeConductiveLidBalance(columns, columnIndex);

    // Exact integral of lithospheric mantle thermal density anomaly Delta p(z) = rho_m g alpha (T_m - T_ref) (H_L - z)
    // strictly inside the load-bearing lithosphere [0, H_L] (never integrating fluid asthenosphere down to 250 km):
    //   int_0^{H_L} Delta p(z) dz = 0.5 * rho_m * g * alpha * (T_m - T_ref) * H_L^2
    const double plumeLithospherePotential =
        0.5 * mantleDensity * gravity * alpha * (mantleTemperature - referenceMantleTemperatureKelvin) *
        lidBalance.lithosphereThicknessMeters * lidBalance.lithosphereThicknessMeters;

    return plumeLithospherePotential + detail::computeColumnCrustalAndLidGpeNewtonsPerMeter(
                                           columns, columnIndex, lidBalance, columns.basaltThicknessMeters[columnIndex],
                                           columns.felsicThicknessMeters[columnIndex], supportPassiveMarginEquilibrium);
}

// Consistent crustal thickness stiffness H_b * (dU_GPE/dH_b) + H_f * (dU_GPE/dH_f) [N/m] for Kaus, Muhlhaus & May
// (2010, PEPI) implicit free-surface/GPE stabilization of the thin-viscous-sheet velocity solve. Evaluates the exact
// homogeneous directional derivative d/d(lambda) U((1+lambda)H_b, (1+lambda)H_f)|_{lambda=0} so thermal weakening of
// sub-Moho continental brittle/Peierls support F_support(H_b, H_f) is captured consistently alongside buoyancy growth.
[[nodiscard]] inline double computeColumnCrustalGpeStiffnessNewtonsPerMeter(
    const PlanetColumns& columns, std::uint32_t columnIndex, bool supportPassiveMarginEquilibrium = true) noexcept {
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    if (!(basaltThickness > 0.0) && !(felsicThickness > 0.0)) {
        return 0.0;
    }
    const auto lidBalance = detail::computeConductiveLidBalance(columns, columnIndex);
    constexpr double relativePerturbation = 1.0e-5;
    const double upperPotential = detail::computeColumnCrustalAndLidGpeNewtonsPerMeter(
        columns, columnIndex, lidBalance, basaltThickness * (1.0 + relativePerturbation),
        felsicThickness * (1.0 + relativePerturbation), supportPassiveMarginEquilibrium);
    const double lowerPotential = detail::computeColumnCrustalAndLidGpeNewtonsPerMeter(
        columns, columnIndex, lidBalance, basaltThickness * (1.0 - relativePerturbation),
        felsicThickness * (1.0 - relativePerturbation), supportPassiveMarginEquilibrium);
    return std::max(0.0, (upperPotential - lowerPotential) / (2.0 * relativePerturbation));
}

} // namespace derivean::simulation::planetColumns
