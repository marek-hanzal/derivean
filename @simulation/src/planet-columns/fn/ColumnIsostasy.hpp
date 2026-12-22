// Cohesive column isostasy & lithospheric GPE owner (360 lines): exposes Airy+Pratt isostatic elevation declaration,
// coupled quartz-crust + sub-Moho olivine continental brittle/Peierls support force (exact 1D Dirichlet radiogenic
// geotherm), Jordan isopycnic conductive-lid balance with sub-Moho keel depth, pure conservative depth-integrated
// lithospheric GPE, and exact homogeneous crustal GPE stiffness for Kaus (2010) free-surface stabilization.
#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::planetColumns {

// Recomputes basalt/felsic thicknesses and exact Airy + Pratt isostatic elevation (zero solid-angle mean).
void computeColumnIsostasy(PlanetColumns& columns, core::WorkQueue* workQueue = nullptr) noexcept;

// Unit-agnostic C-infinity smooth softplus excess above a threshold:
//   softplus(x, s) = s * log(1 + exp(x / s)) with x = value - threshold and s = transitionScale,
// strictly smooth and >= 0 everywhere (reduces to max(0, value - threshold) when transitionScale <= 0).
[[nodiscard]] inline double smoothExcessAboveThreshold(double value, double threshold,
                                                       double transitionScale) noexcept {
    const double difference = value - threshold;
    if (!(transitionScale > 0.0)) {
        return std::max(0.0, difference);
    }
    const double scaled = difference / transitionScale;
    if (scaled > 30.0) {
        return difference;
    }
    if (scaled < -30.0) {
        return 0.0;
    }
    return transitionScale * std::log1p(std::exp(scaled));
}

// Effective chemically depleted sub-Moho cratonic keel depth strictly bounded inside [H_crust, H_L] so isostatic
// elevation and lithospheric GPE share an identical Jordan (1978) sub-Moho keel geometry.
[[nodiscard]] inline double computeEffectiveSubMohoKeelDepthMeters(double cratonicKeelThicknessMeters,
                                                                   double lithosphereThicknessMeters,
                                                                   double crustThicknessMeters) noexcept {
    return std::min(std::max(0.0, cratonicKeelThicknessMeters),
                    std::max(0.0, lithosphereThicknessMeters - std::max(0.0, crustThicknessMeters)));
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
    constexpr double continentalRadiogenicWattsPerCubicMeter = continentalRadiogenicHeatProductionWattsPerCubicMeter;
    constexpr double continentalConductivityWattsPerMeterKelvin =
        thermodynamics::felsicEquationOfState.thermalConductivityWattsPerMeterKelvin;
    constexpr double frictionCoefficient = 0.60;
    constexpr double rockCohesionPascals = 20.0e6;
    constexpr double felsicDensity = referenceFelsicDensityKilogramsPerCubicMeter;

    const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
    if (!(felsicThickness > 1.0) || surfaceTemperature >= quartzBrittleDuctileTransitionKelvin) {
        return {};
    }

    // Full Jordan (1978) / Jaupart & Mareschal (2003) cratonic tectosphere thermal depth H_L + H_keel protects mature
    // Archean cratons from thermal softening even when oceanic upper-mantle potential temperatures reach 1800-1900 K.
    // Exact 1D steady Dirichlet geotherm with T(0) = T_s, T(H_lid) = T_m and uniform radiogenic heating A in [0, H_f]:
    //   g_0 = (T_m - T_s) / H_lid + (A * H_f / k) * (1 - 0.5 * H_f / H_lid),
    // integrating T'(z) = g_0 - (A / k) * z to exact T(H_f) = T_s + (H_f / H_lid) * (T_m - T_s) + (A * H_f^2 / (2k)) *
    // (1 - H_f / H_lid).
    const double thermalLidMeters = std::max(
        columns.lithosphereThicknessMeters[columnIndex] + columns.cratonicKeelThicknessMeters[columnIndex], 1000.0);
    const double mantleContrastKelvin =
        std::max(0.0, columns.mantleTemperatureKelvin[columnIndex] - surfaceTemperature);
    const double effectiveFelsicInLidMeters = std::min(felsicThickness, thermalLidMeters);
    const double felsicLidFraction = effectiveFelsicInLidMeters / thermalLidMeters;
    const double surfaceGeothermKelvinPerMeter =
        (mantleContrastKelvin / thermalLidMeters) +
        ((continentalRadiogenicWattsPerCubicMeter * effectiveFelsicInLidMeters) /
         continentalConductivityWattsPerMeterKelvin) *
            (1.0 - 0.5 * felsicLidFraction);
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
    constexpr double continentalRadiogenicWattsPerCubicMeter = continentalRadiogenicHeatProductionWattsPerCubicMeter;
    constexpr double continentalConductivityWattsPerMeterKelvin =
        thermodynamics::felsicEquationOfState.thermalConductivityWattsPerMeterKelvin;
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
    const double mohoDepthMeters = felsicThickness + basaltThickness;
    const double mohoFraction = std::clamp(mohoDepthMeters / thermalLidMeters, 0.0, 1.0);
    const double radiogenicHeatingKelvin =
        ((continentalRadiogenicWattsPerCubicMeter * felsicThickness * felsicThickness) /
         (2.0 * continentalConductivityWattsPerMeterKelvin)) *
        (1.0 - mohoFraction);
    const double mohoTemperatureKelvin =
        std::min(mantleTemperature, surfaceTemperature + mohoFraction * mantleContrastKelvin + radiogenicHeatingKelvin);

    if (mohoTemperatureKelvin < olivineBrittleDuctileTransitionKelvin && thermalLidMeters > mohoDepthMeters) {
        const double subMohoThicknessMeters = thermalLidMeters - mohoDepthMeters;
        const double subMohoGeothermKelvinPerMeter =
            (mantleTemperature - mohoTemperatureKelvin) / subMohoThicknessMeters;
        double subMohoStrongThicknessMeters = subMohoThicknessMeters;
        if (subMohoGeothermKelvinPerMeter > 1.0e-9) {
            subMohoStrongThicknessMeters = std::clamp((olivineBrittleDuctileTransitionKelvin - mohoTemperatureKelvin) /
                                                          subMohoGeothermKelvinPerMeter,
                                                      0.0, subMohoThicknessMeters);
        }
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

// Jordan (1978) isopycnic sub-Moho keel neutralization of the conductive thermal lid deficit: places the chemically
// depleted harzburgite keel strictly below the Moho inside [H_crust, H_L] with exact depth-integrated buoyancy moment,
// remaining strictly bounded without reversing sign. Shared identically by lithospheric GPE and Kaus GPE stiffness.
[[nodiscard]] inline ConductiveLidBalance computeConductiveLidBalanceForCrustThicknesses(
    const PlanetColumns& columns, std::uint32_t columnIndex, double basaltThickness, double felsicThickness) noexcept {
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
    const double clampedBasaltThickness = std::max(0.0, basaltThickness);
    const double clampedFelsicThickness = std::max(0.0, felsicThickness);
    const double crustThickness = clampedBasaltThickness + clampedFelsicThickness;
    const double effectiveKeelDepthMeters = computeEffectiveSubMohoKeelDepthMeters(
        columns.cratonicKeelThicknessMeters[columnIndex], lithosphereThickness, crustThickness);
    const double crustRootDepthMeters =
        (referenceFelsicDensityKilogramsPerCubicMeter / mantleDensity) * clampedFelsicThickness +
        (referenceBasaltDensityKilogramsPerCubicMeter / mantleDensity) * clampedBasaltThickness;
    const double rawKeelNeutralization =
        gravity * keelDeficit * effectiveKeelDepthMeters *
        (crustRootDepthMeters + 0.5 * (1.0 - keelDeficit / mantleDensity) * effectiveKeelDepthMeters);
    const double netConductiveLidDeficit =
        conductiveLidDeficit > 0.0
            ? smoothExcessAboveThreshold(conductiveLidDeficit, rawKeelNeutralization, 0.05 * conductiveLidDeficit)
            : 0.0;
    return ConductiveLidBalance{
        .lithosphereThicknessMeters = lithosphereThickness,
        .conductiveLidDeficitNewtonsPerMeter = conductiveLidDeficit,
        .netConductiveLidDeficitNewtonsPerMeter = netConductiveLidDeficit,
        .realizedKeelNeutralizationNewtonsPerMeter = std::max(0.0, conductiveLidDeficit - netConductiveLidDeficit),
    };
}

[[nodiscard]] inline ConductiveLidBalance computeConductiveLidBalance(const PlanetColumns& columns,
                                                                      std::uint32_t columnIndex) noexcept {
    return computeConductiveLidBalanceForCrustThicknesses(
        columns, columnIndex, columns.basaltThicknessMeters[columnIndex], columns.felsicThicknessMeters[columnIndex]);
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
    // Pure conservative gravitational potential energy U_GPE: never subtract spatially varying lithospheric strength
    // F_support(x) from scalar U_GPE (which would introduce phantom -grad(F_support) body forces); intact continental
    // passive-margin resistance is enforced via pairwise antisymmetric Molnar & Lyon-Caen (1988) edge resistance on
    // crustAndLidDeltaGpe in SolvePlateVelocity.hpp.
    static_cast<void>(columnIndex);
    static_cast<void>(supportPassiveMarginEquilibrium);
    return -lidBalance.netConductiveLidDeficitNewtonsPerMeter + basaltPotential + rawCrustalFelsicPotential;
}

} // namespace detail

// Exact conservative depth-integrated lithospheric Gravitational Potential Energy U_GPE [N/m] integrated across the
// load-bearing lithospheric column [0, H_L] relative to compensation depth Z_c (Turcotte & Schubert 2014 Ch. 6 Eq.
// 6.382; Artyushkov 1973; Fleitout & Froidevaux 1982; Jordan 1978).
// Under Jordan's (1978) Isopycnic Hypothesis, chemically depleted sub-Moho cratonic keels neutralize the negative
// conductive-lid thermal density excess pointwise without creating an unphysical outward explosion.
// Note: supportPassiveMarginEquilibrium is retained strictly for API compatibility; passive-margin mechanical
// resistance is enforced via pairwise antisymmetric Molnar & Lyon-Caen (1988) edge resistance on crustAndLidDeltaGpe
// in SolvePlateVelocity.hpp rather than subtracted from scalar U_GPE.
struct ColumnLithosphericGpeComponents {
    double plumeGpeNewtonsPerMeter = 0.0;
    double crustAndLidGpeNewtonsPerMeter = 0.0;
    double continentalSupportForceNewtonsPerMeter = 0.0;
};

// Pure conservative decomposition U_GPE = plumeGpe + crustAndLidGpe paired with the column's Molnar & Lyon-Caen (1988)
// integrated lithospheric support force F_lith [N/m]. Separating dynamic plume GPE from crustal+lid GPE lets the plate
// solver apply exact pairwise antisymmetric edge resistance to continental crustal margins (strictly bounded by
// |Delta U_eff| <= |Delta U|, zero phantom +grad(F_support) explosion, zero reversed ocean-to-continent push) while
// preserving 100% oceanic ridge push and 100% dynamic mantle plume GPE.
[[nodiscard]] inline ColumnLithosphericGpeComponents computeColumnLithosphericGpeComponents(
    const PlanetColumns& columns, std::uint32_t columnIndex, double referenceMantleTemperatureKelvin) noexcept {
    constexpr double mantleDensity = referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double alpha = mantleThermalExpansionCoefficientPerKelvin;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    const auto lidBalance =
        detail::computeConductiveLidBalanceForCrustThicknesses(columns, columnIndex, basaltThickness, felsicThickness);

    // Exact integral of Pratt lithospheric mantle thermal pressure anomaly Delta P(z) = rho_m g alpha (Z_c - z) *
    // (T_m - T_ref) across the load-bearing lithosphere [0, H_L] (with H_L = min(lithosphereThickness, Z_c)):
    //   int_0^{H_L} Delta P(z) dz = rho_m * g * alpha * (T_m - T_ref) * (Z_c * H_L - 0.5 * H_L^2).
    const double lithosphereThickness = lidBalance.lithosphereThicknessMeters;
    const double plumeLithospherePotential =
        mantleDensity * gravity * alpha * (mantleTemperature - referenceMantleTemperatureKelvin) *
        (isostaticCompensationDepthMeters * lithosphereThickness - 0.5 * lithosphereThickness * lithosphereThickness);
    const double crustAndLidPotential = detail::computeColumnCrustalAndLidGpeNewtonsPerMeter(
        columns, columnIndex, lidBalance, basaltThickness, felsicThickness, false);
    const double supportForce =
        felsicThickness > 1.0
            ? computeContinentalLithosphereSupportForThicknesses(columns, columnIndex, basaltThickness, felsicThickness)
            : 0.0;
    return ColumnLithosphericGpeComponents{
        .plumeGpeNewtonsPerMeter = plumeLithospherePotential,
        .crustAndLidGpeNewtonsPerMeter = crustAndLidPotential,
        .continentalSupportForceNewtonsPerMeter = supportForce,
    };
}

[[nodiscard]] inline double computeColumnLithosphericGpeNewtonsPerMeter(
    const PlanetColumns& columns, std::uint32_t columnIndex, double referenceMantleTemperatureKelvin,
    bool supportPassiveMarginEquilibrium = false) noexcept {
    (void)supportPassiveMarginEquilibrium;
    const auto components =
        computeColumnLithosphericGpeComponents(columns, columnIndex, referenceMantleTemperatureKelvin);
    return components.plumeGpeNewtonsPerMeter + components.crustAndLidGpeNewtonsPerMeter;
}

// Consistent crustal thickness stiffness H_b * (dU_GPE/dH_b) + H_f * (dU_GPE/dH_f) [N/m] for Kaus, Muhlhaus & May
// (2010, PEPI) implicit free-surface/GPE stabilization of the thin-viscous-sheet velocity solve. Evaluates the exact
// homogeneous directional derivative d/d(lambda) U((1+lambda)H_b, (1+lambda)H_f)|_{lambda=0} of pure conservative
// crustal + sub-Moho-keel GPE (supportPassiveMarginEquilibrium is retained for API compatibility only).
[[nodiscard]] inline double computeColumnCrustalGpeStiffnessNewtonsPerMeter(
    const PlanetColumns& columns, std::uint32_t columnIndex, bool supportPassiveMarginEquilibrium = true) noexcept {
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    if (!(basaltThickness > 0.0) && !(felsicThickness > 0.0)) {
        return 0.0;
    }
    constexpr double relativePerturbation = 1.0e-5;
    const double upperBasaltThickness = basaltThickness * (1.0 + relativePerturbation);
    const double upperFelsicThickness = felsicThickness * (1.0 + relativePerturbation);
    const double lowerBasaltThickness = basaltThickness * (1.0 - relativePerturbation);
    const double lowerFelsicThickness = felsicThickness * (1.0 - relativePerturbation);
    const auto upperLidBalance = detail::computeConductiveLidBalanceForCrustThicknesses(
        columns, columnIndex, upperBasaltThickness, upperFelsicThickness);
    const auto lowerLidBalance = detail::computeConductiveLidBalanceForCrustThicknesses(
        columns, columnIndex, lowerBasaltThickness, lowerFelsicThickness);
    const double upperPotential = detail::computeColumnCrustalAndLidGpeNewtonsPerMeter(
        columns, columnIndex, upperLidBalance, upperBasaltThickness, upperFelsicThickness,
        supportPassiveMarginEquilibrium);
    const double lowerPotential = detail::computeColumnCrustalAndLidGpeNewtonsPerMeter(
        columns, columnIndex, lowerLidBalance, lowerBasaltThickness, lowerFelsicThickness,
        supportPassiveMarginEquilibrium);
    return std::max(0.0, (upperPotential - lowerPotential) / (2.0 * relativePerturbation));
}

} // namespace derivean::simulation::planetColumns
