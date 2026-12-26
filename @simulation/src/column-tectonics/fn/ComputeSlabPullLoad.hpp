#pragma once

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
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

// Pure Archimedes negative buoyancy load of a lithospheric column relative to underlying asthenosphere [kg/m^2]
// (Cloos 1993; Ito & Kennedy 1971; Turcotte & Schubert 2014 Ch. 6 Eq. 6.378):
//   B_slab = max(0, 0.5*rho_m*alpha_V*(T_m - T_s)*H_L + (rho_ecl - rho_m)*H_b_ecl
//                   - (rho_m - rho_b)*H_b_buoyant - (rho_m - rho_f)*H_f - dRho_k*H_k)
[[nodiscard]] inline double computeColumnNegativeBuoyancyKilogramsPerSquareMeter(
    const planetColumns::PlanetColumns& columns, std::uint32_t columnIndex) noexcept {
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double thermalExpansionCoefficient = planetColumns::mantleThermalExpansionCoefficientPerKelvin;
    const double lithosphereThickness = columns.lithosphereThicknessMeters[columnIndex];
    const double coolingContrast =
        std::max(0.0, columns.mantleTemperatureKelvin[columnIndex] - columns.surfaceTemperatureKelvin[columnIndex]);
    const double thermalExcessLoad =
        0.5 * mantleDensity * thermalExpansionCoefficient * coolingContrast * lithosphereThickness;
    // Cloos (1993, GSA Bull. 105:715-737, Table 1 & Fig. 4): normal <= 7 km oceanic MORB crust subducts past 60 km and
    // transforms to dense eclogite, whereas excess overthickened plateau/arc basalt (> 7 km) stays positively buoyant
    // at shallow trench depths and resists whole-plate subduction.
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double subductableOceanicBasaltMeters = std::min(basaltThickness, equilibriumRidgeBasaltThicknessMeters);
    const double excessPlateauBasaltMeters = std::max(0.0, basaltThickness - subductableOceanicBasaltMeters);
    const double eclogitizedFraction = computeEclogitizationMaturityFraction(lithosphereThickness);
    const double buoyantBasaltThickness =
        subductableOceanicBasaltMeters * (1.0 - eclogitizedFraction) + excessPlateauBasaltMeters;
    const double eclogitizedBasaltThickness = subductableOceanicBasaltMeters * eclogitizedFraction;
    const double basaltBuoyancy =
        (mantleDensity - planetColumns::referenceBasaltDensityKilogramsPerCubicMeter) * buoyantBasaltThickness;
    const double eclogiteExcessLoad =
        std::max(0.0, thermodynamics::eclogiteEquationOfState.referenceDensityKilogramsPerCubicMeter - mantleDensity) *
        eclogitizedBasaltThickness;
    const double felsicBuoyancy = (mantleDensity - planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) *
                                  columns.felsicThicknessMeters[columnIndex];
    const double surfaceIronMass = columns.surfaceIronMassKilograms[columnIndex];
    double ironExcessLoad = 0.0;
    if (surfaceIronMass > 0.0) {
        const double area = std::max(columns.grid->cellAreasSquareMeters[columnIndex], 1.0);
        const double ironThickness =
            surfaceIronMass / (planetColumns::referenceIronDensityKilogramsPerCubicMeter * area);
        ironExcessLoad =
            std::max(0.0, planetColumns::referenceIronDensityKilogramsPerCubicMeter - mantleDensity) * ironThickness;
    }
    const double keelBuoyancy = planetColumns::cratonicKeelDensityDeficitKilogramsPerCubicMeter *
                                columns.cratonicKeelThicknessMeters[columnIndex];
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
