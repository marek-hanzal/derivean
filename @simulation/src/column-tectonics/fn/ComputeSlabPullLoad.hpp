#pragma once

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnDecompressionEquilibrium.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Ito & Kennedy (1971) / Cloos (1993) smooth oceanic gabbro-to-eclogite maturity fraction as a function of thermal
// lithosphere thickness H_L [m]: onset at eclogitizationMaturityLithosphereScaleMeters (18 km, transition width 10 km),
// preserving Cloos's ~15-20 Myr oceanic neutral-buoyancy crossover while keeping nascent ridge lids (< 18 km) buoyant.
[[nodiscard]] inline double computeEclogitizationMaturityFraction(double lithosphereThicknessMeters) noexcept {
    const double excessMaturityDepth =
        std::max(0.0, lithosphereThicknessMeters - eclogitizationMaturityLithosphereScaleMeters);
    const double maturityRatio = excessMaturityDepth / eclogitizationMaturityTransitionWidthMeters;
    return (maturityRatio * maturityRatio) / (1.0 + maturityRatio * maturityRatio);
}

// Exact C^2 antiderivative F(u) = integral_0^u smoothstep(t) dt of cubic smoothstep(t) = 3t^2 - 2t^3 on [0, 1]
// extended continuously by 0 for u <= 0 and (u - 0.5) for u >= 1.
[[nodiscard]] inline double integrateSmoothStepUnitInterval(double normalizedCoordinate) noexcept {
    if (!(normalizedCoordinate > 0.0)) {
        return 0.0;
    }
    if (normalizedCoordinate >= 1.0) {
        return normalizedCoordinate - 0.5;
    }
    const double cubed = normalizedCoordinate * normalizedCoordinate * normalizedCoordinate;
    return cubed * (1.0 - 0.5 * normalizedCoordinate);
}

// Smooth P-T depth-integrated mafic eclogitization fraction in [0, 1] across [1.30 GPa, 1.85 GPa] (Hacker, Abers &
// Peacock 2003, JGR 108(B1):2029; Ito & Kennedy 1971; Cloos 1993): combines exact in-situ lithostatic overburden
// pressure across the mafic layer [P_top, P_Moho] with mature descending-slab trench-hinge burial pressure driven by
// the cold sub-Moho mantle lithosphere (H_sub = max(0, H_L - H_crust)) and smoothly attenuated by buoyant felsic
// overburden, eliminating the artificial min(h_b, 7 km) truncation cliff while preserving Cloos neutral buoyancy.
[[nodiscard]] inline double computeMaficEclogitizationFraction(double basaltThicknessMeters,
                                                               double felsicThicknessMeters,
                                                               double totalCrustThicknessMeters,
                                                               double lithosphereThicknessMeters,
                                                               double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!(basaltThicknessMeters > 0.0) || !(surfaceGravityMetersPerSecondSquared > 0.0)) {
        return 0.0;
    }
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    const double clampedFelsic = std::max(0.0, felsicThicknessMeters);
    const double clampedTotalCrust = std::max(totalCrustThicknessMeters, basaltThicknessMeters + clampedFelsic);
    const double mohoPressurePascals = planetColumns::computeLithostaticPressurePascals(
        clampedTotalCrust, basaltThicknessMeters, clampedFelsic, surfaceGravityMetersPerSecondSquared);
    const double basaltTopPressurePascals = std::max(
        0.0, mohoPressurePascals - basaltDensity * surfaceGravityMetersPerSecondSquared * basaltThicknessMeters);

    const double eclogiteMaturityFraction = computeEclogitizationMaturityFraction(lithosphereThicknessMeters);
    const double subMohoMantleLidMeters = std::max(0.0, lithosphereThicknessMeters - clampedTotalCrust);
    const double subMohoSupportFactor = subMohoMantleLidMeters / (subMohoMantleLidMeters + 0.5 * basaltThicknessMeters);
    const double felsicEntryRatio = clampedFelsic / slabDescentFelsicBuoyancyScaleMeters;
    const double felsicEntryFactor = 1.0 / (1.0 + felsicEntryRatio * felsicEntryRatio);
    const double slabDescentPressurePascals =
        (mantleDensity * surfaceGravityMetersPerSecondSquared * matureSlabDescentReferenceDepthMeters) *
        eclogiteMaturityFraction * subMohoSupportFactor * felsicEntryFactor;

    constexpr double pressureSpanPascals =
        eclogiteTransitionFullPressurePascals - eclogiteTransitionOnsetPressurePascals;
    const double topCoordinate =
        (basaltTopPressurePascals + slabDescentPressurePascals - eclogiteTransitionOnsetPressurePascals) /
        pressureSpanPascals;
    const double mohoCoordinate =
        (mohoPressurePascals + slabDescentPressurePascals - eclogiteTransitionOnsetPressurePascals) /
        pressureSpanPascals;
    const double coordinateSpan = mohoCoordinate - topCoordinate;
    if (!(coordinateSpan > 1.0e-9)) {
        return math::evaluateSmoothStep01(0.5 * (topCoordinate + mohoCoordinate));
    }
    return std::clamp(
        (integrateSmoothStepUnitInterval(mohoCoordinate) - integrateSmoothStepUnitInterval(topCoordinate)) /
            coordinateSpan,
        0.0, 1.0);
}

// Pure Archimedes negative buoyancy load of a lithospheric column relative to underlying asthenosphere [kg/m^2]
// (Hacker, Abers & Peacock 2003; Cloos 1993; Ito & Kennedy 1971; Turcotte & Schubert 2014 Ch. 6 Eq. 6.378):
//   B_slab = max(0, 0.5*rho_m*alpha_V*(T_m - T_s)*H_L + (rho_ecl - rho_m)*H_b_ecl
//                   - (rho_m - rho_b)*H_b_buoyant - (rho_m - rho_f)*H_f - dRho_k*H_k)
[[nodiscard]] inline double computeColumnNegativeBuoyancyKilogramsPerSquareMeter(
    const planetColumns::PlanetColumns& columns, std::uint32_t columnIndex) noexcept {
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double thermalExpansionCoefficient = planetColumns::mantleThermalExpansionCoefficientPerKelvin;
    const double basaltThickness = std::max(0.0, columns.basaltThicknessMeters[columnIndex]);
    const double felsicThickness = std::max(0.0, columns.felsicThicknessMeters[columnIndex]);
    const double ironThickness = planetColumns::computeColumnSurfaceIronThicknessMeters(columns, columnIndex);
    const double totalCrustThickness = std::max(basaltThickness + felsicThickness + ironThickness,
                                                columnIndex < columns.crustalTotalThicknessMeters.size()
                                                    ? columns.crustalTotalThicknessMeters[columnIndex]
                                                    : 0.0);
    const auto lithosphereGeometry =
        planetColumns::computeColumnLithosphereGeometryForCrustThickness(columns, columnIndex, totalCrustThickness);
    const double lithosphereThickness = lithosphereGeometry.thermalLithosphereThicknessMeters;
    const double coolingContrast =
        std::max(0.0, columns.mantleTemperatureKelvin[columnIndex] - columns.surfaceTemperatureKelvin[columnIndex]);
    const double thermalExcessLoad =
        0.5 * mantleDensity * thermalExpansionCoefficient * coolingContrast * lithosphereThickness;
    const double eclogitizedFraction =
        computeMaficEclogitizationFraction(basaltThickness, felsicThickness, totalCrustThickness, lithosphereThickness,
                                           columns.parameters.surfaceGravityMetersPerSecondSquared);
    const double buoyantBasaltThickness = basaltThickness * (1.0 - eclogitizedFraction);
    const double eclogitizedBasaltThickness = basaltThickness * eclogitizedFraction;
    const double basaltBuoyancy =
        (mantleDensity - planetColumns::referenceBasaltDensityKilogramsPerCubicMeter) * buoyantBasaltThickness;
    const double eclogiteExcessLoad =
        std::max(0.0, thermodynamics::eclogiteEquationOfState.referenceDensityKilogramsPerCubicMeter - mantleDensity) *
        eclogitizedBasaltThickness;
    const double felsicBuoyancy =
        (mantleDensity - planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) * felsicThickness;
    const double ironExcessLoad =
        std::max(0.0, planetColumns::referenceIronDensityKilogramsPerCubicMeter - mantleDensity) * ironThickness;
    const double keelBuoyancy = planetColumns::cratonicKeelDensityDeficitKilogramsPerCubicMeter *
                                lithosphereGeometry.effectiveSubMohoKeelThicknessMeters;
    return std::max(0.0, thermalExcessLoad + eclogiteExcessLoad + ironExcessLoad - basaltBuoyancy - felsicBuoyancy -
                             keelBuoyancy);
}

namespace detail {

// Resolves a single strictly antisymmetric signed subduction polarity in [-1, +1] for canonical edge (first, second):
//   > 0 : firstCell subducts beneath secondCell with strength +polarity
//   < 0 : secondCell subducts beneath firstCell with strength -polarity
//   = 0 : exact tie or neither side is negatively buoyant
[[nodiscard]] double computeSignedFaceSubductionPolarity(double loadFirst, double loadSecond, double elevationFirst,
                                                         double elevationSecond,
                                                         const core::Vector3Double& mantleVelocityFirst,
                                                         const core::Vector3Double& mantleVelocitySecond,
                                                         const core::Vector3Double& outwardTangentFromFirst,
                                                         const core::Vector3Double& outwardTangentFromSecond) noexcept;

// Recomputes authoritative per-column negative slab buoyancy loads [kg/m^2] in place and returns the global maximum.
[[nodiscard]] double recomputeColumnSlabPullBuoyancyLoads(planetColumns::PlanetColumns& columns,
                                                          core::WorkQueue* workQueue = nullptr);

// Internal read-only-capable subduction pull and channel hinge-drag evaluator for zero-mutation mid-Picard refresh.
void evaluateSlabPullForces(
    const planetColumns::PlanetColumns& columns, std::vector<core::Vector3Double>& slabPullForcesNewtonsOutput,
    double& maximumSlabPullLoadOutput, core::WorkQueue* workQueue, std::span<const double> activeEdgeYieldFraction,
    std::vector<double>* slabDragStiffnessNewtonsSecondsPerMeterOutput, bool recomputeBuoyancyLoad,
    std::span<const core::Vector3Double> overridePlateVelocityVectorsMetersPerSecond,
    planetColumns::PlanetColumns* diagnosticsColumnsOutput, bool writeTrenchForceDiagnostics = true);

} // namespace detail

// Compute parallel bitwise-deterministic trench-directed slab-pull body force b_slab [N] on negatively buoyant
// subducting oceanic columns AND Conrad & Lithgow-Bertelloni (2004, JGR 109, B10407) trench-rollback slab suction
// pulling overriding plates (including continental margins) toward adjacent sinking slabs across damaged convergent
// trenches (zero on divergent ridges, 1T == NT deterministic).
void computeSlabPullForces(planetColumns::PlanetColumns& columns,
                           std::vector<core::Vector3Double>& slabPullForcesNewtonsOutput,
                           double& maximumSlabPullLoadOutput, core::WorkQueue* workQueue = nullptr,
                           std::span<const double> activeEdgeYieldFraction = {},
                           std::vector<double>* slabDragStiffnessNewtonsSecondsPerMeterOutput = nullptr,
                           bool recomputeBuoyancyLoad = true);

} // namespace derivean::simulation::columnTectonics
