#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/schema/ClassifiedCrustBoundary.hpp"
#include "crust-evolution/schema/CrustCellState.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"
#include "tectonic-plates/schema/PlateBoundaryKind.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::crustEvolution {

[[nodiscard]] inline double sanitizeNonNegativeFinite(double value) noexcept {
    return (std::isfinite(value) && value > 0.0) ? value : 0.0;
}

// Refresh derived crustal thickness, felsic continental fraction, and mass-weighted bulk density from conserved
// per-cell basalt, continental felsic, and sediment column masses.
inline void refreshDerivedCrustCellProperties(CrustCellState& cell) noexcept {
    const double basaltMass = sanitizeNonNegativeFinite(cell.oceanicBasaltMassPerSquareMeter);
    const double continentalMass = sanitizeNonNegativeFinite(cell.continentalFelsicMassPerSquareMeter);
    const double sedimentMass = sanitizeNonNegativeFinite(cell.sedimentMassPerSquareMeter);
    cell.oceanicBasaltMassPerSquareMeter = basaltMass;
    cell.continentalFelsicMassPerSquareMeter = continentalMass;
    cell.sedimentMassPerSquareMeter = sedimentMass;

    const double totalMass = basaltMass + continentalMass + sedimentMass;
    const double basaltThickness = basaltMass / oceanicBasaltDensityKilogramsPerCubicMeter;
    const double continentalThickness = continentalMass / continentalFelsicDensityKilogramsPerCubicMeter;
    const double sedimentThickness = sedimentMass / sedimentDensityKilogramsPerCubicMeter;
    const double totalThickness = basaltThickness + continentalThickness + sedimentThickness;

    cell.crustThicknessMeters = totalThickness;
    if (totalMass > minimumCrustMassColumnKilogramsPerSquareMeter && totalThickness > 0.0) {
        cell.continentalCrustFraction = std::clamp(continentalMass / totalMass, 0.0, 1.0);
        cell.meanCrustDensityKilogramsPerCubicMeter = totalMass / totalThickness;
    } else {
        cell.continentalCrustFraction = 0.0;
        cell.meanCrustDensityKilogramsPerCubicMeter = 0.0;
    }
}

[[nodiscard]] inline double computeContinentalThicknessMeters(const CrustCellState& cell) noexcept {
    return sanitizeNonNegativeFinite(cell.continentalFelsicMassPerSquareMeter) /
           continentalFelsicDensityKilogramsPerCubicMeter;
}

[[nodiscard]] inline double computeBasaltThicknessMeters(const CrustCellState& cell) noexcept {
    return sanitizeNonNegativeFinite(cell.oceanicBasaltMassPerSquareMeter) / oceanicBasaltDensityKilogramsPerCubicMeter;
}

[[nodiscard]] inline bool isContinentalCrustCell(const CrustCellState& cell) noexcept {
    return computeContinentalThicknessMeters(cell) >= continentalClassificationMinimumThicknessMeters &&
           cell.continentalCrustFraction >= continentalClassificationMinimumFelsicFraction;
}

// Mid-ocean ridge adiabatic decompression melt thickness (McKenzie & Bickle 1988; White, McKenzie & O'Nions 1992;
// Herzberg et al. 2007, 2010): scales as ((T_p - T_onset) / (T_ref - T_onset))^1.5, reaching 7.0 km at modern
// ambient sub-ridge potential temperature 1,623 K (1,350 C) and capped at 25 km in hot Archean regimes.
[[nodiscard]] inline double computeRidgeDecompressionCrustThicknessMeters(
    double mantlePotentialTemperatureKelvin) noexcept {
    if (!std::isfinite(mantlePotentialTemperatureKelvin) ||
        mantlePotentialTemperatureKelvin <= decompressionMeltOnsetPotentialTemperatureKelvin) {
        return 0.0;
    }
    const double normalizedExcess =
        (mantlePotentialTemperatureKelvin - decompressionMeltOnsetPotentialTemperatureKelvin) /
        (modernMidOceanRidgePotentialTemperatureKelvin - decompressionMeltOnsetPotentialTemperatureKelvin);
    const double thickness =
        modernMidOceanRidgeCrustThicknessMeters * std::pow(normalizedExcess, ridgeDecompressionMeltExponent);
    return std::clamp(thickness, 0.0, maximumRidgeDecompressionCrustThicknessMeters);
}

// Smooth GDH1-like oceanic thermal plate thickness (Parsons & Sclater 1977; Stein & Stein 1992):
// h(age) = h_plate * tanh(2.32 * sqrt(kappa * age) / h_plate), matching half-space cooling at young ages and
// saturating smoothly at ~95 km in old ocean basins.
[[nodiscard]] inline double computeOceanicThermalLithosphereThicknessMeters(double plateThermalAgeSeconds) noexcept {
    if (!std::isfinite(plateThermalAgeSeconds) || plateThermalAgeSeconds <= 0.0) {
        return 0.0;
    }
    const double halfSpaceThickness =
        halfSpaceCoolingThicknessFactor *
        std::sqrt(oceanicLithosphereThermalDiffusivitySquareMetersPerSecond * plateThermalAgeSeconds);
    return oceanicPlateAsymptoticThermalThicknessMeters *
           std::tanh(halfSpaceThickness / oceanicPlateAsymptoticThermalThicknessMeters);
}

// Net lithospheric subduction negative buoyancy column anomaly (kg/m^2, positive = denser than asthenosphere ->
// negatively buoyant and capable of sinking; negative = buoyant crust resisting subduction; Cloos 1993;
// Green & Ringwood 1967; Turcotte & Schubert 2014 Ch. 4 & 6). Uses thermal plate cooling age rather than bulk rock
// age so fresh intraplate hotspot volcanic caps cannot thermally rejuvenate a mature oceanic slab.
[[nodiscard]] inline double computeColumnSubductionBuoyancyKilogramsPerSquareMeter(
    const CrustCellState& cell, double mantlePotentialTemperatureKelvin, double surfaceTemperatureKelvin) noexcept {
    if (!std::isfinite(mantlePotentialTemperatureKelvin) || !std::isfinite(surfaceTemperatureKelvin)) {
        return 0.0;
    }
    const double mantleReferenceDensity = tectonicPlates::lithosphereReferenceDensityKilogramsPerCubicMeter;
    const double temperatureDropKelvin = std::max(0.0, mantlePotentialTemperatureKelvin - surfaceTemperatureKelvin);
    const double thermalPlateAgeSeconds = sanitizeNonNegativeFinite(cell.plateThermalAgeSeconds);
    const double thermalLithosphereThickness = computeOceanicThermalLithosphereThicknessMeters(thermalPlateAgeSeconds);
    const double thermalNegativeBuoyancy = 0.5 * mantleReferenceDensity *
                                           secularThermal::mantleThermalExpansivityPerKelvin * temperatureDropKelvin *
                                           thermalLithosphereThickness;

    const double basaltThickness = computeBasaltThicknessMeters(cell);
    const double continentalThickness = computeContinentalThicknessMeters(cell);
    const double sedimentThickness =
        sanitizeNonNegativeFinite(cell.sedimentMassPerSquareMeter) / sedimentDensityKilogramsPerCubicMeter;
    const double normalizedAge = std::clamp(thermalPlateAgeSeconds / slabEclogitizationTransitionAgeSeconds, 0.0, 1.0);
    const double eclogitizationFraction = normalizedAge * normalizedAge * (3.0 - 2.0 * normalizedAge);
    const double effectiveBasaltSlabDensity = oceanicBasaltDensityKilogramsPerCubicMeter +
                                              eclogitizationFraction * (subductedEclogiteDensityKilogramsPerCubicMeter -
                                                                        oceanicBasaltDensityKilogramsPerCubicMeter);
    const double crustalPositiveBuoyancy =
        (mantleReferenceDensity - effectiveBasaltSlabDensity) * basaltThickness +
        (mantleReferenceDensity - continentalFelsicDensityKilogramsPerCubicMeter) * continentalThickness +
        (mantleReferenceDensity - sedimentDensityKilogramsPerCubicMeter) * sedimentThickness;

    return thermalNegativeBuoyancy - crustalPositiveBuoyancy;
}

// Transmitted slab-pull force per unit trench length (N/m) for a negatively buoyant subducting oceanic plate
// (Forsyth & Uyeda 1975; Conrad & Lithgow-Bertelloni 2002; Schellart 2004; Turcotte & Schubert 2014 Ch. 6 §6.22).
[[nodiscard]] inline double computeSlabPullForcePerMeterNewtons(double subductingBuoyancyKilogramsPerSquareMeter,
                                                                double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!std::isfinite(subductingBuoyancyKilogramsPerSquareMeter) || subductingBuoyancyKilogramsPerSquareMeter <= 0.0 ||
        !std::isfinite(surfaceGravityMetersPerSecondSquared) || surfaceGravityMetersPerSecondSquared <= 0.0) {
        return 0.0;
    }
    const double forcePerMeter = slabPullEffectiveTransmissionFactor * subductingBuoyancyKilogramsPerSquareMeter *
                                 surfaceGravityMetersPerSecondSquared * upperMantleSlabPullDepthMeters;
    return std::clamp(forcePerMeter, 0.0, maximumSlabPullForcePerMeterNewtons);
}

// Classify a tectonic plate boundary into its physical crustal regime. Oceanic subduction requires positive gravity
// AND strictly negative buoyancy (subductionBuoyancy > 0) on the subducting oceanic side (Cloos 1993); two positively
// buoyant young oceanic plates cannot initiate subduction or generate arc crust.
[[nodiscard]] inline ClassifiedCrustBoundary classifyCrustBoundary(
    tectonicPlates::PlateBoundaryKind kinematicKind, const CrustCellState& firstCell, const CrustCellState& secondCell,
    double firstSubductionBuoyancy, double secondSubductionBuoyancy, double surfaceGravityMetersPerSecondSquared,
    std::uint32_t firstCellIndex, std::uint32_t secondCellIndex) noexcept {
    using enum tectonicPlates::PlateBoundaryKind;
    switch (kinematicKind) {
    case Interior:
        return {CrustBoundaryRole::Interior, 0};
    case Transform:
        return {CrustBoundaryRole::TransformFault, 0};
    case Stationary:
        return {CrustBoundaryRole::StationarySuture, 0};
    case Divergent: {
        const bool anyContinental = isContinentalCrustCell(firstCell) || isContinentalCrustCell(secondCell);
        return {anyContinental ? CrustBoundaryRole::ContinentalRift : CrustBoundaryRole::DivergentRidge, 0};
    }
    case Convergent: {
        const bool firstContinental = isContinentalCrustCell(firstCell);
        const bool secondContinental = isContinentalCrustCell(secondCell);
        if (firstContinental && secondContinental) {
            return {CrustBoundaryRole::ContinentalCollision, 0};
        }
        const bool gravityActive =
            std::isfinite(surfaceGravityMetersPerSecondSquared) && surfaceGravityMetersPerSecondSquared > 0.0;
        if (firstContinental != secondContinental) {
            const double oceanicBuoyancy = firstContinental ? secondSubductionBuoyancy : firstSubductionBuoyancy;
            if (gravityActive && std::isfinite(oceanicBuoyancy) && oceanicBuoyancy > 0.0) {
                return {CrustBoundaryRole::OceanicSubduction, firstContinental ? std::int8_t{1} : std::int8_t{-1}};
            }
            return {CrustBoundaryRole::StationarySuture, 0};
        }
        const double maximumBuoyancy = std::max(firstSubductionBuoyancy, secondSubductionBuoyancy);
        if (!gravityActive || !std::isfinite(maximumBuoyancy) || maximumBuoyancy <= 0.0) {
            return {CrustBoundaryRole::StationarySuture, 0};
        }
        if (firstSubductionBuoyancy != secondSubductionBuoyancy) {
            return {CrustBoundaryRole::OceanicSubduction,
                    firstSubductionBuoyancy > secondSubductionBuoyancy ? std::int8_t{-1} : std::int8_t{1}};
        }
        return {CrustBoundaryRole::OceanicSubduction,
                firstCellIndex < secondCellIndex ? std::int8_t{-1} : std::int8_t{1}};
    }
    }
    return {CrustBoundaryRole::Interior, 0};
}

} // namespace derivean::simulation::crustEvolution
