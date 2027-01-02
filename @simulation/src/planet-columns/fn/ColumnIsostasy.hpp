#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnGeotherm.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/schema/BedrockElevationRefreshHook.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::planetColumns {

// Recomputes basalt/felsic thicknesses and exact Airy + Pratt isostatic elevation (zero solid-angle mean), explicitly
// resetting flexuralDeflectionMeters to 0.0 (use for t = 0 initialization or immediately before evolveColumnFlexure).
void computeColumnIsostasy(PlanetColumns& columns, core::WorkQueue* workQueue = nullptr);

// Recomputes basalt/felsic thicknesses and exact Airy + Pratt isostatic equilibrium elevation while preserving active
// flexuralDeflectionMeters intact on top of the zero-mean unflexed equilibrium surface.
void refreshColumnIsostasyPreservingFlexure(PlanetColumns& columns, core::WorkQueue* workQueue = nullptr);

// Recomputes basaltThicknessMeters and felsicThicknessMeters from current crustal masses without disturbing committed
// elevationMeters or flexuralDeflectionMeters.
void refreshColumnCrustalThicknesses(PlanetColumns& columns, core::WorkQueue* workQueue = nullptr);

// Refreshes crustal thicknesses and bedrock elevation through an optional caller-supplied hook (e.g. quasi-static
// asthenospheric relaxation during short substeps), defaulting to flexure-preserving Airy + Pratt isostasy.
inline void invokeBedrockElevationRefresh(PlanetColumns& columns, core::WorkQueue* workQueue,
                                          const BedrockElevationRefreshHook* refreshHook = nullptr) {
    if (refreshHook != nullptr && refreshHook->refreshFunction != nullptr) {
        refreshHook->refreshFunction(columns, workQueue, refreshHook->context);
    } else {
        refreshColumnIsostasyPreservingFlexure(columns, workQueue);
    }
}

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

// Shared Jordan (1975, 1978, 1988), Lachenbruch & Morgan (1990), Jaupart & Mareschal (2003), and Lee, Luffi & Chin
// (2011) exact 1D steady Dirichlet conductive + radiogenic continental geotherm partition across the crustal layer
// [0, H_crust] and sub-Moho mantle lithosphere [H_crust, H_L] (matching ColumnGeotherm.hpp identically):
//   - T(z) satisfies -k_eff * T''(z) = A(t) on [0, H_f], T''(z) = 0 on [H_f, H_L], T(0) = T_s, T(H_L) = T_m
//   - radiogenicTemperatureRise = min(T_m - T_s, A(t) * H_f^2 / (2 * k_eff))  (monotone T(z) <= T_m everywhere)
//   - totalThermalSubsidence = 0.5 * alpha_m * ((T_m - T_s) * H_L - radiogenicTemperatureRise * (H_L - (2/3) * H_f))
//   - subMohoThermalSubsidence = 0.5 * alpha_m * (T_m - T_Moho) * H_sub
//                              = 0.5 * alpha_m * ((T_m - T_s) - radiogenicTemperatureRise) * H_sub^2 / H_L
//   - crustalThermalSubsidence = totalThermalSubsidence - subMohoThermalSubsidence
// Reduces identically to the exact linear geotherm when H_f == 0 (oceanic lithosphere) or T_s >= T_m (magma ocean),
// while capturing radiogenic crustal warming and Moho temperature coupling on differentiated felsic platforms.
struct ColumnSubMohoThermalProfile {
    double totalCrustThicknessMeters = 0.0;
    double thermalLithosphereThicknessMeters = 0.0;
    double subMohoMantleLidThicknessMeters = 0.0;
    double effectiveSubMohoKeelThicknessMeters = 0.0;
    double effectiveFelsicInLidThicknessMeters = 0.0;
    double coolingContrastKelvin = 0.0;
    double radiogenicTemperatureRiseKelvin = 0.0;
    double mohoTemperatureKelvin = 0.0;
    double totalThermalSubsidenceMeters = 0.0;
    double crustalThermalSubsidenceMeters = 0.0;
    double subMohoThermalSubsidenceMeters = 0.0;
    double rawKeelUpliftMeters = 0.0;
    double netSubMohoThermalSubsidenceMeters = 0.0;
    double netTotalThermalSubsidenceMeters = 0.0;
};

[[nodiscard]] inline ColumnSubMohoThermalProfile computeColumnSubMohoThermalProfileForDimensions(
    double surfaceTemperatureKelvin, double mantleTemperatureKelvin, double totalCrustThicknessMeters,
    double thermalLithosphereThicknessMeters, double effectiveSubMohoKeelThicknessMeters,
    double felsicThicknessMeters = 0.0, double basaltThicknessMeters = 0.0,
    double crustalThermalResistanceSquareMeterKelvinPerWatt = 0.0,
    double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds) noexcept {
    const double clampedCrustMeters = std::max(0.0, totalCrustThicknessMeters);
    const double clampedLithosphereMeters =
        std::clamp(thermalLithosphereThicknessMeters, 0.0, maximumLithosphereThicknessMeters);
    const double subMohoLidMeters = std::max(0.0, clampedLithosphereMeters - clampedCrustMeters);
    const double effectiveKeelMeters = std::clamp(effectiveSubMohoKeelThicknessMeters, 0.0, subMohoLidMeters);
    const double effectiveFelsicInLidMeters =
        std::clamp(felsicThicknessMeters, 0.0, std::min(clampedCrustMeters, clampedLithosphereMeters));
    const double coolingContrastKelvin = std::max(0.0, mantleTemperatureKelvin - surfaceTemperatureKelvin);

    double radiogenicTemperatureRiseKelvin = 0.0;
    if (coolingContrastKelvin > 0.0 && effectiveFelsicInLidMeters > 0.0) {
        const double effectiveConductivity = computeStratifiedCrustalConductivityWattsPerMeterKelvin(
            clampedCrustMeters, crustalThermalResistanceSquareMeterKelvinPerWatt, basaltThicknessMeters,
            felsicThicknessMeters);
        const double radiogenicHeatProduction = computeFelsicRadiogenicHeatProductionWattsPerCubicMeter(elapsedSeconds);
        const double rawRadiogenicTemperatureRiseKelvin =
            (radiogenicHeatProduction * effectiveFelsicInLidMeters * effectiveFelsicInLidMeters) /
            (2.0 * effectiveConductivity);
        radiogenicTemperatureRiseKelvin = std::min(coolingContrastKelvin, rawRadiogenicTemperatureRiseKelvin);
    }

    const double mohoFraction =
        clampedLithosphereMeters > 0.0 ? std::clamp(clampedCrustMeters / clampedLithosphereMeters, 0.0, 1.0) : 1.0;
    const double mohoTemperatureKelvin = surfaceTemperatureKelvin + mohoFraction * coolingContrastKelvin +
                                         radiogenicTemperatureRiseKelvin * (1.0 - mohoFraction);
    const double totalThermalSubsidenceMeters =
        0.5 * mantleThermalExpansionCoefficientPerKelvin *
        (coolingContrastKelvin * clampedLithosphereMeters -
         radiogenicTemperatureRiseKelvin * (clampedLithosphereMeters - (2.0 / 3.0) * effectiveFelsicInLidMeters));
    const double subMohoThermalSubsidenceMeters =
        (clampedLithosphereMeters > 0.0 && subMohoLidMeters > 0.0)
            ? (0.5 * mantleThermalExpansionCoefficientPerKelvin *
               (coolingContrastKelvin - radiogenicTemperatureRiseKelvin) *
               ((subMohoLidMeters * subMohoLidMeters) / clampedLithosphereMeters))
            : 0.0;
    const double crustalThermalSubsidenceMeters =
        std::max(0.0, totalThermalSubsidenceMeters - subMohoThermalSubsidenceMeters);
    const double rawKeelUpliftMeters =
        (cratonicKeelDensityDeficitKilogramsPerCubicMeter / referenceMantleDensityKilogramsPerCubicMeter) *
        effectiveKeelMeters;
    const double netSubMohoThermalSubsidenceMeters =
        (subMohoThermalSubsidenceMeters > 0.0 && rawKeelUpliftMeters > 0.0)
            ? smoothExcessAboveThreshold(subMohoThermalSubsidenceMeters, rawKeelUpliftMeters,
                                         0.05 * subMohoThermalSubsidenceMeters)
            : subMohoThermalSubsidenceMeters;

    return ColumnSubMohoThermalProfile{
        .totalCrustThicknessMeters = clampedCrustMeters,
        .thermalLithosphereThicknessMeters = clampedLithosphereMeters,
        .subMohoMantleLidThicknessMeters = subMohoLidMeters,
        .effectiveSubMohoKeelThicknessMeters = effectiveKeelMeters,
        .effectiveFelsicInLidThicknessMeters = effectiveFelsicInLidMeters,
        .coolingContrastKelvin = coolingContrastKelvin,
        .radiogenicTemperatureRiseKelvin = radiogenicTemperatureRiseKelvin,
        .mohoTemperatureKelvin = mohoTemperatureKelvin,
        .totalThermalSubsidenceMeters = totalThermalSubsidenceMeters,
        .crustalThermalSubsidenceMeters = crustalThermalSubsidenceMeters,
        .subMohoThermalSubsidenceMeters = subMohoThermalSubsidenceMeters,
        .rawKeelUpliftMeters = rawKeelUpliftMeters,
        .netSubMohoThermalSubsidenceMeters = netSubMohoThermalSubsidenceMeters,
        .netTotalThermalSubsidenceMeters = crustalThermalSubsidenceMeters + netSubMohoThermalSubsidenceMeters,
    };
}

[[nodiscard]] inline ColumnSubMohoThermalProfile computeColumnSubMohoThermalProfile(
    const PlanetColumns& columns, std::uint32_t columnIndex, double totalCrustThicknessMeters,
    double elapsedSeconds = -1.0) noexcept {
    const auto lithosphereGeometry =
        computeColumnLithosphereGeometryForCrustThickness(columns, columnIndex, totalCrustThicknessMeters);
    const double resolvedElapsedSeconds = elapsedSeconds < 0.0 ? columns.elapsedSeconds : elapsedSeconds;
    const double crustalThermalResistance =
        columnIndex < columns.crustalThermalResistanceSquareMeterKelvinPerWatt.size()
            ? columns.crustalThermalResistanceSquareMeterKelvinPerWatt[columnIndex]
            : 0.0;
    return computeColumnSubMohoThermalProfileForDimensions(
        columns.surfaceTemperatureKelvin[columnIndex], columns.mantleTemperatureKelvin[columnIndex],
        lithosphereGeometry.totalCrustThicknessMeters, lithosphereGeometry.thermalLithosphereThicknessMeters,
        lithosphereGeometry.effectiveSubMohoKeelThicknessMeters, columns.felsicThicknessMeters[columnIndex],
        columns.basaltThicknessMeters[columnIndex], crustalThermalResistance, resolvedElapsedSeconds);
}

// Coupled continental conductive + radiogenic brittle upper-crust lid thickness [m] and Anderson (1905) / Byerlee
// (1978) / Molnar & Lyon-Caen (1988) integrated normal-faulting lithospheric support force F_support [N/m] down to the
// quartz brittle-ductile transition (623 K; Kohlstedt, Evans & Mackwell 1995; Jaupart & Mareschal 2003).
struct ContinentalBrittleSupport {
    double brittleCrustThicknessMeters = 0.0;
    double integratedSupportForceNewtonsPerMeter = 0.0;
};

[[nodiscard]] ContinentalBrittleSupport computeContinentalBrittleSupportForThickness(
    const PlanetColumns& columns, std::uint32_t columnIndex, double felsicThickness,
    double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds,
    double planetaryHydrationFraction = -1.0) noexcept;

[[nodiscard]] ContinentalBrittleSupport computeContinentalBrittleSupport(
    const PlanetColumns& columns, std::uint32_t columnIndex,
    double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds,
    double planetaryHydrationFraction = -1.0) noexcept;

// Total integrated continental lithospheric normal-faulting support force F_lith [N/m] combining the upper-crust
// quartz brittle lid (623 K dry / 573 K wet BDT; Molnar & Lyon-Caen 1988) with the sub-Moho olivine lid capped by the
// 300 MPa Peierls plasticity limit (Kohlstedt, Evans & Mackwell 1995; Burov & Diament 1995; Hirth & Kohlstedt 1996):
// depleted cratonic harzburgite keels (>= 60 km) and dry planets sustain the 973 K dry olivine transition, whereas
// hydrated non-cratonic continental margins transition smoothly to the 773 K wet olivine transition. Passing the
// sentinel planetaryHydrationFraction < 0 resolves hydration via computePlanetarySurfaceHydrationFraction.
[[nodiscard]] double computeContinentalLithosphereSupportForThicknesses(
    const PlanetColumns& columns, std::uint32_t columnIndex, double basaltThickness, double felsicThickness,
    double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds,
    double planetaryHydrationFraction = -1.0) noexcept;

[[nodiscard]] double computeContinentalLithosphereSupportNewtonsPerMeter(
    const PlanetColumns& columns, std::uint32_t columnIndex,
    double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds,
    double planetaryHydrationFraction = -1.0) noexcept;

// Exact conservative depth-integrated lithospheric Gravitational Potential Energy U_GPE [N/m] integrated across the
// load-bearing lithospheric column [0, H_L] relative to compensation depth Z_c (Turcotte & Schubert 2014 Ch. 6 Eq.
// 6.382; Artyushkov 1973; Fleitout & Froidevaux 1982; Jordan 1978).
struct ColumnLithosphericGpeComponents {
    double plumeGpeNewtonsPerMeter = 0.0;
    double plumeThermalPressureSensitivityNewtonsPerMeterKelvin = 0.0;
    double crustAndLidGpeNewtonsPerMeter = 0.0;
    double continentalSupportForceNewtonsPerMeter = 0.0;
};

// Pure conservative decomposition U_GPE = plumeGpe + crustAndLidGpe paired with the column's Molnar & Lyon-Caen (1988)
// integrated lithospheric support force F_lith [N/m]. Passing elapsedSeconds < 0 resolves columns.elapsedSeconds.
[[nodiscard]] ColumnLithosphericGpeComponents computeColumnLithosphericGpeComponents(
    const PlanetColumns& columns, std::uint32_t columnIndex, double referenceMantleTemperatureKelvin,
    double elapsedSeconds = -1.0, double planetaryHydrationFraction = -1.0) noexcept;

[[nodiscard]] double computeColumnLithosphericGpeNewtonsPerMeter(const PlanetColumns& columns,
                                                                 std::uint32_t columnIndex,
                                                                 double referenceMantleTemperatureKelvin,
                                                                 double elapsedSeconds = -1.0,
                                                                 double planetaryHydrationFraction = -1.0) noexcept;

// Authoritative local lithospheric gravitational potential energy per horizontal area U_GPE [J/m^2] relative to the
// fixed reference convecting mantle state (forsterite solidReferenceTemperatureKelvin = 1600 K), sharing the exact
// stratigraphic Airy moment, radiogenic conductive lid deficit, Jordan keel neutralization, and Pratt thermal
// buoyancy kernel with ColumnLithosphericPotential.cpp.
[[nodiscard]] double computeColumnLithosphericGravitationalPotentialEnergyPerSquareMeter(
    const PlanetColumns& columns, std::uint32_t columnIndex, double elapsedSeconds = -1.0) noexcept;

// Consistent crustal thickness stiffness H_b * (dU_GPE/dH_b) + H_f * (dU_GPE/dH_f) [N/m] for Kaus, Muhlhaus & May
// (2010, PEPI) implicit free-surface/GPE stabilization of the thin-viscous-sheet velocity solve.
[[nodiscard]] double computeColumnCrustalGpeStiffnessNewtonsPerMeter(const PlanetColumns& columns,
                                                                     std::uint32_t columnIndex,
                                                                     double elapsedSeconds = -1.0) noexcept;

} // namespace derivean::simulation::planetColumns
