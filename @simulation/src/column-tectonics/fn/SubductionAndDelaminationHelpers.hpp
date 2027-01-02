#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ColumnDecompressionMelting.hpp"
#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnGeotherm.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/HydrousSolidusDepression.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

[[nodiscard]] inline double computeSubductionWedgeHydrousMeltFraction(const planetColumns::PlanetColumns& columns,
                                                                      std::size_t cellIndex,
                                                                      double cellAreaSquareMeters,
                                                                      double planetaryHydrationFraction) noexcept {
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    const double localWaterDepthMeters =
        std::max(0.0, columns.waterMassKilograms[cellIndex]) / (cellAreaSquareMeters * waterDensity);
    const double localSeafloorHydration = localWaterDepthMeters / (localWaterDepthMeters + 500.0);
    // Vacuum Earth analytical controls (enableAtmosphere == false) retain hydrated-Earth reference arc efficiency while
    // still responding monotonically if local water mass is explicitly supplied; atmospheric planets scale strictly
    // with planetary surface hydration and local slab seafloor water (Schmidt & Poli 1998; Katz et al. 2003).
    const double slabHydrationFactor = columns.parameters.enableAtmosphere
                                           ? (planetaryHydrationFraction * (0.40 + 0.60 * localSeafloorHydration))
                                           : (0.75 + 0.50 * localSeafloorHydration);
    const double bulkWedgeWaterWeightPercent = referenceSubductionWedgeWaterWeightPercent * slabHydrationFactor;
    const double pressureGigaPascals = subductionWedgeMeltingPressurePascals * 1.0e-9;
    const double solidusDepressionKelvin = thermodynamics::evaluateBulkRockHydrousSolidusDepressionKelvin(
        bulkWedgeWaterWeightPercent, thermodynamics::referenceHydrousPartialMeltFraction, pressureGigaPascals);

    constexpr auto& mantleEquation = thermodynamics::forsteriteEquationOfState;
    constexpr auto& solidus = mantleEquation.solidus;
    constexpr auto& liquidus = *mantleEquation.liquidus;
    static_assert(subductionWedgeMeltingPressurePascals == 2.5e9 && solidus.referenceTemperatureKelvin == 1370.0 &&
                  solidus.pressureScalePascals == 2.75e9 && solidus.exponent == 0.295 &&
                  liquidus.referenceTemperatureKelvin == 2000.0 && liquidus.pressureScalePascals == 9.0e9 &&
                  liquidus.exponent == 0.358 && mantleEquation.thermalExpansionCoefficientPerKelvin == 3.0e-5 &&
                  mantleEquation.referenceDensityKilogramsPerCubicMeter == 3300.0 &&
                  mantleEquation.specificHeatCapacityJoulesPerKilogramKelvin == 1200.0 &&
                  silicateMantleMeltingLatentHeatJoulesPerKilogram == 4.0e5);
    // Exact compile-time IEEE-754 values for 2.5 GPa peridotite wedge solidus/liquidus and adiabat (zero guard checks).
    constexpr double drySolidusKelvin = 1657.9232310382818;
    constexpr double adiabaticTemperatureMultiplier = 1.0191198819043807;
    constexpr double meltingEnthalpySpanKelvin = 858.84880486970246;

    const double wedgeTemperatureKelvin = columns.mantleTemperatureKelvin[cellIndex] * adiabaticTemperatureMultiplier;
    const double hydrousSolidusKelvin = std::max(600.0, drySolidusKelvin - solidusDepressionKelvin);
    if (!(wedgeTemperatureKelvin > hydrousSolidusKelvin)) {
        return 0.0;
    }
    return std::clamp(primaryArcMeltToFelsicEfficiency *
                          ((wedgeTemperatureKelvin - hydrousSolidusKelvin) / meltingEnthalpySpanKelvin),
                      0.0, maximumSubductionArcFelsicConversionFraction);
}

[[nodiscard]] inline double computeDelaminationThermalLidUpliftMeters(const planetColumns::PlanetColumns& columns,
                                                                      std::uint32_t columnIndex,
                                                                      double totalCrustThickness,
                                                                      double delaminatedLidMeters,
                                                                      double elapsedSeconds = -1.0) noexcept {
    const double resolvedElapsedSeconds = elapsedSeconds < 0.0 ? columns.elapsedSeconds : elapsedSeconds;
    const double crustalThermalResistance =
        columnIndex < columns.crustalThermalResistanceSquareMeterKelvinPerWatt.size()
            ? columns.crustalThermalResistanceSquareMeterKelvinPerWatt[columnIndex]
            : 0.0;
    const auto beforeProfile = planetColumns::computeColumnSubMohoThermalProfile(
        columns, columnIndex, totalCrustThickness, resolvedElapsedSeconds);
    const double updatedLithosphereMeters =
        std::max(planetColumns::minimumLithosphereThicknessMeters,
                 columns.lithosphereThicknessMeters[columnIndex] - delaminatedLidMeters);
    const double afterThermalLidMeters = std::max(updatedLithosphereMeters, totalCrustThickness);
    const double afterEffectiveKeelMeters = std::min(beforeProfile.effectiveSubMohoKeelThicknessMeters,
                                                     std::max(0.0, afterThermalLidMeters - totalCrustThickness));
    const auto afterProfile = planetColumns::computeColumnSubMohoThermalProfileForDimensions(
        columns.surfaceTemperatureKelvin[columnIndex], columns.mantleTemperatureKelvin[columnIndex],
        totalCrustThickness, afterThermalLidMeters, afterEffectiveKeelMeters,
        columns.felsicThicknessMeters[columnIndex], columns.basaltThicknessMeters[columnIndex],
        crustalThermalResistance, resolvedElapsedSeconds);
    return std::max(0.0, beforeProfile.netTotalThermalSubsidenceMeters - afterProfile.netTotalThermalSubsidenceMeters);
}

struct EclogiteDelaminationEvaluation {
    double delaminatedLidMeters = 0.0;
    double delaminatedBasaltMassKilograms = 0.0;
    double delaminationDecayFraction = 0.0;
};

// Gravity-scaled Kay & Kay (1993) / Bird (1979) / Houseman & Molnar (1997) / Jull & Kelemen (2001) Rayleigh-Taylor
// delamination of dense sub-Moho mantle lithosphere + eclogitized mafic lower-crustal root above P_ecl = 1.80 GPa.
[[nodiscard]] inline EclogiteDelaminationEvaluation evaluateCellEclogiteRootDelamination(
    const planetColumns::PlanetColumns& columns, std::size_t cellIndex, double basaltThickness, double felsicThickness,
    double totalCrustThickness, double area, double availableBasaltMass, double localRecycledBasaltMass,
    double solidFraction, double baseRetention, double logBaseRetention,
    const CrustalDifferentiationParameters& parameters) noexcept {
    EclogiteDelaminationEvaluation evaluation{};
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double basaltBuoyancyFactor = (mantleDensity - basaltDensity) / mantleDensity;
    const double gravity = parameters.surfaceGravityMetersPerSecondSquared;
    const double silicateMohoPressurePascals =
        computeLithostaticPressurePascals(totalCrustThickness, basaltThickness, felsicThickness, gravity);
    const double stratifiedMohoPressurePascals =
        cellIndex < columns.crustalTotalMassPerAreaKilogramsPerSquareMeter.size()
            ? (std::max(0.0, columns.crustalTotalMassPerAreaKilogramsPerSquareMeter[cellIndex]) * gravity)
            : 0.0;
    const double mohoPressurePascals = std::max(silicateMohoPressurePascals, stratifiedMohoPressurePascals);
    const double pressureOverdrive = math::evaluateSmoothStep(
        eclogiteDelaminationPressureThresholdPascals,
        eclogiteDelaminationPressureThresholdPascals + eclogiteDelaminationPressureRampPascals, mohoPressurePascals);
    const double subMohoLidMeters = std::max(0.0, columns.lithosphereThicknessMeters[cellIndex] - totalCrustThickness);
    const double excessLidMeters = std::max(0.0, subMohoLidMeters - minimumDelaminatedSubMohoLidMeters);
    const auto lithosphereGeometry = planetColumns::computeColumnLithosphereGeometryForCrustThickness(
        columns, static_cast<std::uint32_t>(cellIndex), totalCrustThickness);
    const double crustalThermalResistance = cellIndex < columns.crustalThermalResistanceSquareMeterKelvinPerWatt.size()
                                                ? columns.crustalThermalResistanceSquareMeterKelvinPerWatt[cellIndex]
                                                : 0.0;
    const double mohoTemperatureKelvin = planetColumns::computeColumnMohoTemperatureKelvin(
        columns.surfaceTemperatureKelvin[cellIndex], columns.mantleTemperatureKelvin[cellIndex], felsicThickness,
        totalCrustThickness, lithosphereGeometry.thermalLithosphereThicknessMeters, parameters.elapsedSeconds,
        crustalThermalResistance, basaltThickness);
    const double thermalDelaminationMobility =
        math::evaluateSmoothStep(eclogiteDelaminationMinimumMohoTemperatureKelvin,
                                 eclogiteDelaminationFullMohoTemperatureKelvin, mohoTemperatureKelvin);
    if (pressureOverdrive > 0.0 && thermalDelaminationMobility > 0.0 && excessLidMeters > 0.0) {
        const double normalizedExcess = excessLidMeters / eclogiteDelaminationNonlinearExcessScaleMeters;
        const double rateExponent = solidFraction * pressureOverdrive * thermalDelaminationMobility;
        const double decayFactor = (rateExponent == 1.0) ? baseRetention : std::exp(logBaseRetention * rateExponent);
        const double decayFactorSquared = decayFactor * decayFactor;
        const double remainingExcessLidMeters =
            (excessLidMeters * decayFactor) /
            std::sqrt(1.0 + 2.0 * normalizedExcess * normalizedExcess * (1.0 - decayFactorSquared));
        double delaminatedLidMeters = std::max(0.0, excessLidMeters - remainingExcessLidMeters);
        evaluation.delaminationDecayFraction = std::clamp(1.0 - decayFactor, 0.0, 1.0);
        const double lidUpliftMeters = computeDelaminationThermalLidUpliftMeters(
            columns, static_cast<std::uint32_t>(cellIndex), totalCrustThickness, delaminatedLidMeters,
            parameters.elapsedSeconds);
        const double eclogitizedBasaltMeters =
            std::clamp((mohoPressurePascals - eclogiteDelaminationPressureThresholdPascals) /
                           std::max(basaltDensity * gravity, 1.0),
                       0.0, basaltThickness);
        const double rawDetachedBasaltMeters = eclogitizedBasaltMeters * (1.0 - decayFactor);
        const double upliftSafeBasaltMeters =
            std::max(0.0, (0.40 * lidUpliftMeters) / std::max(basaltBuoyancyFactor, 1.0e-6));
        const double detachedBasaltMeters = std::min(rawDetachedBasaltMeters, upliftSafeBasaltMeters);
        const double remainingBasaltAfterSubduction = std::max(0.0, availableBasaltMass - localRecycledBasaltMass);
        evaluation.delaminatedBasaltMassKilograms =
            std::min(remainingBasaltAfterSubduction, detachedBasaltMeters * basaltDensity * area);
        const double appliedDetachedBasaltMeters = evaluation.delaminatedBasaltMassKilograms / (basaltDensity * area);
        evaluation.delaminatedLidMeters = delaminatedLidMeters + appliedDetachedBasaltMeters;
    }
    return evaluation;
}

} // namespace derivean::simulation::columnTectonics::detail
