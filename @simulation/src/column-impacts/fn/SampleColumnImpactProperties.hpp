// Cohesive column impact target, atmosphere, and two-layer viscoelastic relaxation sampler (294 lines): resolves
// projectile EOS composition, crustal load-bearing competence, hydrostatic atmospheric entry profiles, and closed-form
// Cathles (1975) / Solomon, Comer & Head (1982) two-layer biharmonic Stokes crater relaxation rates.
#pragma once

#include "column-impacts/schema/ProjectileMaterialComposition.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnImpacts {

// Resolves continuous projectile constituent mass fractions and specific heat directly from BolideSpeciesCatalog EOS
// (safe even on single-species catalogs where metallicIronSpeciesKey aliases silicateChondriticSpeciesKey).
[[nodiscard]] inline ProjectileMaterialComposition resolveProjectileMaterialComposition(
    const crustalImpacts::BolideSpeciesCatalog& speciesCatalog, std::uint8_t projectileSpeciesKey) noexcept {
    if (speciesCatalog.metallicIronSpeciesKey != 0U && projectileSpeciesKey == speciesCatalog.metallicIronSpeciesKey) {
        const double ironFraction = std::clamp(speciesCatalog.metallicSpeciesIronMassFraction, 0.0, 1.0);
        return ProjectileMaterialComposition{
            .ironMassFraction = ironFraction,
            .silicateMassFraction = 1.0 - ironFraction,
            .specificHeatCapacityJoulesPerKilogramKelvin =
                speciesCatalog.metallicIronSpecificHeatJoulesPerKilogramKelvin,
        };
    }
    const double ironFraction = std::clamp(speciesCatalog.silicateSpeciesIronMassFraction, 0.0, 1.0);
    return ProjectileMaterialComposition{
        .ironMassFraction = ironFraction,
        .silicateMassFraction = 1.0 - ironFraction,
        .specificHeatCapacityJoulesPerKilogramKelvin =
            speciesCatalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin,
    };
}

[[nodiscard]] inline double computeColumnSolidCrustCompetence(const planetColumns::PlanetColumns& columns,
                                                              std::uint32_t cellIndex) noexcept {
    // Minimum possible solidus across basalt (1320 K), felsic (1120 K), and iron (1811 K) is felsicSolidus;
    // at liquidFraction == 0.0, smoothMeltMobilityFactor(0.0) = 7.69e-13 < 0.25 -> competence is identically 1.0.
    if (columns.surfaceTemperatureKelvin[cellIndex] <= planetColumns::felsicSolidusTemperatureKelvin &&
        columns.surfaceLiquidFraction[cellIndex] == 0.0) {
        return 1.0;
    }
    const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
    const auto phase = planetColumns::computeCrustPhaseProperties(bulk.felsicMassFraction, bulk.ironMassFraction);
    const double fluidMobility = columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[cellIndex]);
    return crustalImpacts::computeSolidCrustCompetenceFactor(columns.surfaceTemperatureKelvin[cellIndex],
                                                             phase.solidusTemperatureKelvin,
                                                             phase.liquidusTemperatureKelvin, fluidMobility);
}

// Resolves hydrostatic surface air density [kg/m^3] and isothermal scale height [m] from authoritative PlanetColumns
// atmosphere state (exact 0.0 in vacuum when enableAtmosphere == false or surfacePressurePascals <= 0).
inline void resolveColumnAtmosphericEntryProfile(const planetColumns::PlanetColumns& columns,
                                                 double fallbackTemperatureKelvin,
                                                 double& surfaceAirDensityKilogramsPerCubicMeterOut,
                                                 double& scaleHeightMetersOut) noexcept {
    surfaceAirDensityKilogramsPerCubicMeterOut = 0.0;
    scaleHeightMetersOut = 8'400.0;
    if (!columns.parameters.enableAtmosphere || !(columns.atmosphere.surfacePressurePascals > 0.0)) {
        return;
    }
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    double scaleHeight = columns.atmosphere.scaleHeightMeters;
    if (!(scaleHeight > 0.0) || !std::isfinite(scaleHeight)) {
        const double molarMass = std::max(columns.atmosphere.meanMolarMassKilogramsPerMole, 0.002);
        const double temperature = std::max(fallbackTemperatureKelvin, 50.0);
        scaleHeight = (material::universalGasConstantJoulesPerMoleKelvin * temperature) / (molarMass * gravity);
    }
    scaleHeight = std::max(scaleHeight, 100.0);
    scaleHeightMetersOut = scaleHeight;
    surfaceAirDensityKilogramsPerCubicMeterOut = columns.atmosphere.surfacePressurePascals / (gravity * scaleHeight);
}

// Single authoritative target sampler shared across Deep-Time planetary bombardment and Day-Time live forecasting.
[[nodiscard]] inline crustalImpacts::LocalImpactTargetProperties sampleColumnImpactTargetProperties(
    const planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
    double escapeVelocityMetersPerSecond) noexcept {
    const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
    const auto phase = planetColumns::computeCrustPhaseProperties(bulk.felsicMassFraction, bulk.ironMassFraction);

    crustalImpacts::LocalImpactTargetProperties target{};
    target.surfaceGravityMetersPerSecondSquared = columns.parameters.surfaceGravityMetersPerSecondSquared;
    target.escapeVelocityMetersPerSecond = escapeVelocityMetersPerSecond;
    target.planetRadiusMeters = columns.parameters.referenceRadiusMeters;
    target.targetDensityKilogramsPerCubicMeter = bulk.bulkDensityKilogramsPerCubicMeter;
    target.surfaceSkinTemperatureKelvin = columns.surfaceTemperatureKelvin[cellIndex];
    target.structuralSolidusTemperatureKelvin = phase.solidusTemperatureKelvin;
    target.structuralLiquidusTemperatureKelvin = phase.liquidusTemperatureKelvin;
    target.targetSpecificHeatJoulesPerKilogramKelvin = phase.specificHeatJoulesPerKilogramKelvin;
    target.targetLatentHeatJoulesPerKilogram = phase.latentHeatJoulesPerKilogram;
    target.surfaceFluidMobilityFactor =
        columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[cellIndex]);
    target.lithosphereThicknessMeters = columns.lithosphereThicknessMeters[cellIndex];
    target.localPlasticDamage =
        cellIndex < columns.brittleDamage.size() ? std::clamp(columns.brittleDamage[cellIndex], 0.0, 1.0) : 0.0;
    resolveColumnAtmosphericEntryProfile(columns, columns.surfaceTemperatureKelvin[cellIndex],
                                         target.surfaceAtmosphericDensityKilogramsPerCubicMeter,
                                         target.atmosphericScaleHeightMeters);
    return target;
}

[[nodiscard]] inline double readPriorDegradationOpticalDepth(const crustalImpacts::CellImpactHistoryTrack& track,
                                                             float degradationScalar) noexcept {
    if (track.knotCount > 0U && track.knotCount <= crustalImpacts::maximumCellImpactHistoryKnotCount) {
        return std::max(static_cast<double>(track.knots[track.knotCount - 1U].cumulativeDegradationOpticalDepth), 0.0);
    }
    const double clampedDegradation = std::clamp(static_cast<double>(degradationScalar), 0.0, 1.0 - 1.0e-9);
    return clampedDegradation > 0.0 ? -std::log(1.0 - clampedDegradation) : 0.0;
}

// Evaluates Solomon, Comer & Head (1982) viscoelastic relaxation rate 1 / tau_visc [s^-1] shared by macro craters and
// large mesoscale bands (Band 0 & Band 1). Uses a two-segment conductive crustal/Moho geotherm consistent with column
// crust & mantle temperatures and composition-aware ShearViscosity.cpp rheology (explicit felsic + iron fractions).
[[nodiscard]] inline double computeColumnCraterViscousRelaxationRatePerSecond(
    const planetColumns::PlanetColumns& columns, std::uint32_t cellIndex, double craterDiameterMeters,
    double gravityMetersPerSecondSquared) noexcept {
    if (!(craterDiameterMeters > 0.0) || !(gravityMetersPerSecondSquared > 0.0)) {
        return 0.0;
    }
    const double flowDepthMeters =
        std::min(crustalImpacts::craterViscousRelaxationDepthToDiameterRatio * craterDiameterMeters,
                 crustalImpacts::craterViscousRelaxationMaximumFlowDepthMeters);
    const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
    const double hostDensity = bulk.bulkDensityKilogramsPerCubicMeter;
    const auto phase = planetColumns::computeCrustPhaseProperties(bulk.felsicMassFraction, bulk.ironMassFraction);
    const double skinTemperatureKelvin = std::max(columns.surfaceTemperatureKelvin[cellIndex], 1.0);
    const double bulkCrustTemperatureKelvin =
        std::max(columns.crustTemperatureKelvin[cellIndex], skinTemperatureKelvin);
    const double mantleTemperatureKelvin =
        std::max(columns.mantleTemperatureKelvin[cellIndex], bulkCrustTemperatureKelvin);
    const double crustThicknessMeters = std::max(bulk.totalThicknessMeters, 1000.0);
    const double rawLithosphereThicknessMeters = std::max(columns.lithosphereThicknessMeters[cellIndex], 0.0);
    const double conductiveCrustFraction = std::clamp(rawLithosphereThicknessMeters / crustThicknessMeters, 0.0, 1.0);
    // Exact mean-conserving piecewise-linear crustal geotherm:
    // - When H_lith >= H_crust (mature conductive crust): linear from T_skin at z = 0 to T_Moho = 2*T_crust - T_skin
    //   at z = H_crust, then linear to T_mantle across [H_crust, H_lith].
    // - When H_lith < H_crust (quenched conductive lid over crystallizing/convecting interior crust): linear from
    //   T_skin to T_interior across [0, H_lith], then isothermal T_interior across [H_lith, H_crust], where
    //   T_interior = T_skin + (T_crust - T_skin) / (1 - 0.5 * H_lith / H_crust) preserves the exact crust mean T_crust
    //   and joins continuously (C^0) at H_lith == H_crust without fabricating mantle temperature inside a mush crust.
    const double interiorCrustTemperatureKelvin =
        std::clamp(skinTemperatureKelvin + (bulkCrustTemperatureKelvin - skinTemperatureKelvin) /
                                               std::max(1.0 - 0.5 * conductiveCrustFraction, 0.5),
                   bulkCrustTemperatureKelvin, mantleTemperatureKelvin);
    const double crustFlowDepthMeters = std::min(flowDepthMeters, crustThicknessMeters);
    double crustFlowTemperatureKelvin = skinTemperatureKelvin;
    if (rawLithosphereThicknessMeters < crustThicknessMeters) {
        const double lidDepthFraction = rawLithosphereThicknessMeters > 0.0
                                            ? std::clamp(crustFlowDepthMeters / rawLithosphereThicknessMeters, 0.0, 1.0)
                                            : 1.0;
        crustFlowTemperatureKelvin =
            skinTemperatureKelvin + lidDepthFraction * (interiorCrustTemperatureKelvin - skinTemperatureKelvin);
    } else {
        const double crustDepthFraction = std::clamp(crustFlowDepthMeters / crustThicknessMeters, 0.0, 1.0);
        crustFlowTemperatureKelvin =
            skinTemperatureKelvin + crustDepthFraction * (interiorCrustTemperatureKelvin - skinTemperatureKelvin);
    }
    const double crustFlowPressurePascals = hostDensity * gravityMetersPerSecondSquared * crustFlowDepthMeters;
    const double fluidMobility = columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[cellIndex]);
    const double crustViscosityPascalSeconds = crustalImpacts::computeCrustalRelaxationViscosityPascalSeconds(
        bulk.felsicMassFraction, bulk.ironMassFraction, crustFlowPressurePascals, crustFlowTemperatureKelvin,
        phase.solidusTemperatureKelvin, phase.liquidusTemperatureKelvin, fluidMobility);

    double effectiveViscosityPascalSeconds = crustViscosityPascalSeconds;
    // Closed-form Cathles (1975, Ch. III) / Solomon, Comer & Head (1982, Eqs. 5-6) two-layer biharmonic Stokes
    // effective viscosity for a viscous crust (thickness H_c, viscosity eta_c) over a mantle peridotite substrate
    // (forsterite EOS, viscosity eta_m) at wavenumber-thickness product x = 2*pi*H_c / D:
    //   eta_eff / eta_c = [r^2*(cosh^2 x + x^2) + 2*r*sinh x*cosh x + (sinh^2 x - x^2)] /
    //                     [r^2*(sinh x*cosh x - x) + r*(cosh^2 x + sinh^2 x) + (sinh x*cosh x + x)],  r = eta_m /
    //                     eta_c.
    // Evaluated unconditionally for x < 20 with mantle depth sampled smoothly at max(flowDepth, H_c) so relaxation is
    // C^1-continuous across flowDepth == H_c and handles both stiff-crust-over-weak-mantle (r << 1) and
    // weak-crust-over-stiff-mantle channel flow (r >> 1) identically without overflow or cancellation.
    const double wavenumberThicknessProduct =
        (2.0 * std::numbers::pi * crustThicknessMeters) / std::max(craterDiameterMeters, 1.0);
    if (wavenumberThicknessProduct < 20.0) {
        const double mantleSampleDepthMeters = std::max(flowDepthMeters, crustThicknessMeters);
        const double lithosphereThicknessMeters = std::max(rawLithosphereThicknessMeters, crustThicknessMeters);
        const double mantleSpanMeters = std::max(lithosphereThicknessMeters - crustThicknessMeters, 1000.0);
        const double mantleDepthFraction =
            std::clamp((mantleSampleDepthMeters - crustThicknessMeters) / mantleSpanMeters, 0.0, 1.0);
        const double mantleFlowTemperatureKelvin =
            interiorCrustTemperatureKelvin +
            mantleDepthFraction * (mantleTemperatureKelvin - interiorCrustTemperatureKelvin);
        const double mantleFlowPressurePascals =
            hostDensity * gravityMetersPerSecondSquared * crustThicknessMeters +
            thermodynamics::forsteriteEquationOfState.referenceDensityKilogramsPerCubicMeter *
                gravityMetersPerSecondSquared * (mantleSampleDepthMeters - crustThicknessMeters);
        const auto [mantleSolidus, mantleLiquidus] = thermodynamics::solidusAndLiquidusTemperaturesKelvin(
            thermodynamics::forsteriteEquationOfState, mantleFlowPressurePascals);
        const double mantleLiquidFraction = std::clamp(
            (mantleFlowTemperatureKelvin - mantleSolidus) / std::max(mantleLiquidus - mantleSolidus, 50.0), 0.0, 1.0);
        const double mantleViscosityPascalSeconds = rheology::computeEffectiveShearViscosityFromEquationOfState(
            thermodynamics::forsteriteEquationOfState, mantleFlowPressurePascals, mantleFlowTemperatureKelvin,
            mantleLiquidFraction);

        const double totalViscosityPascalSeconds = crustViscosityPascalSeconds + mantleViscosityPascalSeconds;
        if (totalViscosityPascalSeconds > 0.0 && std::isfinite(totalViscosityPascalSeconds)) {
            const double crustViscosityWeight = crustViscosityPascalSeconds / totalViscosityPascalSeconds;
            const double mantleViscosityWeight = mantleViscosityPascalSeconds / totalViscosityPascalSeconds;
            const double crustWeightSquared = crustViscosityWeight * crustViscosityWeight;
            const double mantleWeightSquared = mantleViscosityWeight * mantleViscosityWeight;
            const double crossViscosityWeight = crustViscosityWeight * mantleViscosityWeight;

            double scaledNumerator = 0.0;
            double scaledDenominator = 0.0;
            if (wavenumberThicknessProduct < 0.05) {
                const double productSquared = wavenumberThicknessProduct * wavenumberThicknessProduct;
                const double productCubed = productSquared * wavenumberThicknessProduct;
                const double productFourth = productSquared * productSquared;
                const double productFifth = productFourth * wavenumberThicknessProduct;
                const double productSixth = productFourth * productSquared;
                const double productSeventh = productSixth * wavenumberThicknessProduct;
                const double productEighth = productFourth * productFourth;

                const double rigidNumeratorTerm = 1.0 + 2.0 * productSquared + (1.0 / 3.0) * productFourth +
                                                  (2.0 / 45.0) * productSixth + (1.0 / 315.0) * productEighth;
                const double crossNumeratorTerm = 2.0 * wavenumberThicknessProduct + (4.0 / 3.0) * productCubed +
                                                  (4.0 / 15.0) * productFifth + (8.0 / 315.0) * productSeventh;
                const double freeNumeratorTerm =
                    (1.0 / 3.0) * productFourth + (2.0 / 45.0) * productSixth + (1.0 / 315.0) * productEighth;

                const double rigidDenominatorTerm =
                    (2.0 / 3.0) * productCubed + (2.0 / 15.0) * productFifth + (4.0 / 315.0) * productSeventh;
                const double crossDenominatorTerm = 1.0 + 2.0 * productSquared + (2.0 / 3.0) * productFourth +
                                                    (4.0 / 45.0) * productSixth + (2.0 / 315.0) * productEighth;
                const double freeDenominatorTerm = 2.0 * wavenumberThicknessProduct + (2.0 / 3.0) * productCubed +
                                                   (2.0 / 15.0) * productFifth + (4.0 / 315.0) * productSeventh;

                scaledNumerator = mantleWeightSquared * rigidNumeratorTerm + crossViscosityWeight * crossNumeratorTerm +
                                  crustWeightSquared * freeNumeratorTerm;
                scaledDenominator = mantleWeightSquared * rigidDenominatorTerm +
                                    crossViscosityWeight * crossDenominatorTerm +
                                    crustWeightSquared * freeDenominatorTerm;
            } else {
                const double productSquared = wavenumberThicknessProduct * wavenumberThicknessProduct;
                const double exponentialDecay = std::exp(-2.0 * wavenumberThicknessProduct);
                const double oneMinusDecay = -std::expm1(-2.0 * wavenumberThicknessProduct);
                const double onePlusDecay = 1.0 + exponentialDecay;
                const double oneMinusDecaySquared = oneMinusDecay * onePlusDecay;
                const double onePlusDecaySquared = 1.0 + exponentialDecay * exponentialDecay;
                const double fourProductDecay = 4.0 * wavenumberThicknessProduct * exponentialDecay;
                const double fourProductSquaredDecay = 4.0 * productSquared * exponentialDecay;

                const double rigidNumeratorTerm = onePlusDecay * onePlusDecay + fourProductSquaredDecay;
                const double crossNumeratorTerm = 2.0 * oneMinusDecaySquared;
                const double freeNumeratorTerm = std::max(0.0, oneMinusDecay * oneMinusDecay - fourProductSquaredDecay);

                const double rigidDenominatorTerm = std::max(0.0, oneMinusDecaySquared - fourProductDecay);
                const double crossDenominatorTerm = 2.0 * onePlusDecaySquared;
                const double freeDenominatorTerm = oneMinusDecaySquared + fourProductDecay;

                scaledNumerator = mantleWeightSquared * rigidNumeratorTerm + crossViscosityWeight * crossNumeratorTerm +
                                  crustWeightSquared * freeNumeratorTerm;
                scaledDenominator = mantleWeightSquared * rigidDenominatorTerm +
                                    crossViscosityWeight * crossDenominatorTerm +
                                    crustWeightSquared * freeDenominatorTerm;
            }
            if (scaledDenominator > 0.0) {
                const double candidateViscosity = crustViscosityPascalSeconds * (scaledNumerator / scaledDenominator);
                if (candidateViscosity > 0.0 && std::isfinite(candidateViscosity)) {
                    effectiveViscosityPascalSeconds = candidateViscosity;
                }
            }
        }
    }
    const double relaxationTimescaleSeconds =
        (4.0 * std::numbers::pi * effectiveViscosityPascalSeconds) /
        std::max(hostDensity * gravityMetersPerSecondSquared * craterDiameterMeters, 1.0);
    if (!(relaxationTimescaleSeconds > 0.0) || !std::isfinite(relaxationTimescaleSeconds)) {
        return 0.0;
    }
    return 1.0 / relaxationTimescaleSeconds;
}

} // namespace derivean::simulation::columnImpacts
