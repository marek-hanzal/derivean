#pragma once

#include "column-erosion/constant/RockCycleLithologyConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnErosion {

[[nodiscard]] inline double evaluateCrystallineBasementErodibilityMultiplier(
    const planetColumns::PlanetColumns& columns, std::size_t columnIndex) noexcept {
    const double basaltMass = std::max(0.0, columns.basaltMassKilograms[columnIndex]);
    const double felsicMass = std::max(0.0, columns.felsicMassKilograms[columnIndex]);
    const double silicateMass = basaltMass + felsicMass;
    const double felsicFraction = silicateMass > 0.0 ? std::clamp(felsicMass / silicateMass, 0.0, 1.0) : 0.0;
    return crystallineBasaltErodibilityFactor +
           (crystallineFelsicErodibilityFactor - crystallineBasaltErodibilityFactor) * felsicFraction;
}

// Top-down cover-stripping lithology erodibility multiplier K_lith (Stock & Montgomery 1999; Sklar & Dietrich 2001):
// surficial sediment (coarse + fine + stoichiometric CaCO3) shields crystalline basement (basalt / felsic).
[[nodiscard]] inline double evaluateColumnLithologyErodibilityMultiplier(
    const planetColumns::PlanetColumns& columns, std::size_t columnIndex, double cellAreaSquareMeters,
    double netRunoffMetersPerSecond, double carbonDioxidePartialPressurePascals,
    double coverFullMaskDepthMeters = lithologyCoverFullMaskThicknessMeters) noexcept {
    const double clampedArea = std::max(cellAreaSquareMeters, 1.0);
    const double basementErodibility = evaluateCrystallineBasementErodibilityMultiplier(columns, columnIndex);

    const double coarseThickness = std::max(0.0, columns.coarseSiliciclasticMassKilograms[columnIndex]) /
                                   (clampedArea * planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter);
    const double fineThickness = std::max(0.0, columns.fineSiliciclasticMassKilograms[columnIndex]) /
                                 (clampedArea * planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter);
    const double carbonateMass = planetColumns::computeStoichiometricCarbonateMassKilograms(
        columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]);
    const double carbonateThickness =
        carbonateMass / (clampedArea * planetColumns::carbonateRockDensityKilogramsPerCubicMeter);
    const double soilThickness =
        (columnIndex < columns.soilRegolithMassKilograms.size() && columns.soilRegolithMassKilograms[columnIndex] > 0.0)
            ? (columns.soilRegolithMassKilograms[columnIndex] /
               (clampedArea * planetColumns::soilRegolithDensityKilogramsPerCubicMeter))
            : 0.0;
    const double coverThickness = soilThickness > 0.0
                                      ? (coarseThickness + fineThickness + carbonateThickness + soilThickness)
                                      : (coarseThickness + fineThickness + carbonateThickness);
    if (!(coverThickness > 0.0)) {
        return basementErodibility;
    }

    const double lithification = std::clamp(columns.sedimentLithificationFraction[columnIndex], 0.0, 1.0);
    const double coarseErodibility = unlithifiedCoarseSiliciclasticErodibilityFactor * (1.0 - lithification) +
                                     lithifiedSandstoneErodibilityFactor * lithification;
    const double fineErodibility = unlithifiedFineSiliciclasticErodibilityFactor * (1.0 - lithification) +
                                   lithifiedShaleErodibilityFactor * lithification;

    const double runoffFactor = math::evaluateSmoothStep(0.0, carbonateKarstReferenceRunoffMetersPerSecond,
                                                         std::max(0.0, netRunoffMetersPerSecond));
    const double pressureRatio =
        std::max(0.0, carbonDioxidePartialPressurePascals) / carbonateKarstReferenceCarbonDioxidePressurePascals;
    const double carbonDioxideFactor = pressureRatio > 0.0
                                           ? std::min(std::pow(pressureRatio, carbonateKarstCarbonDioxideExponent),
                                                      maximumCarbonateKarstCarbonDioxideFactor)
                                           : 0.0;
    const double carbonateErodibility = carbonateMechanicalErodibilityFactor +
                                        carbonateChemicalKarstDissolutionGain * runoffFactor * carbonDioxideFactor;

    const double sedimentWeightedErodibility = coarseThickness * coarseErodibility + fineThickness * fineErodibility +
                                               carbonateThickness * carbonateErodibility;
    const double coverErodibility =
        (soilThickness > 0.0 ? (sedimentWeightedErodibility + soilThickness * unlithifiedSoilRegolithErodibilityFactor)
                             : sedimentWeightedErodibility) /
        coverThickness;
    const double coverMask = std::clamp(coverThickness / std::max(coverFullMaskDepthMeters, 1.0), 0.0, 1.0);
    return basementErodibility * (1.0 - coverMask) + coverErodibility * coverMask;
}

[[nodiscard]] inline double computeColumnSurficialCoverThicknessMeters(const planetColumns::PlanetColumns& columns,
                                                                       std::size_t columnIndex,
                                                                       double cellAreaSquareMeters) noexcept {
    const double sedimentThickness =
        planetColumns::computeColumnSedimentThicknessMeters(columns, columnIndex, cellAreaSquareMeters);
    if (columnIndex >= columns.soilRegolithMassKilograms.size() ||
        !(columns.soilRegolithMassKilograms[columnIndex] > 0.0)) {
        return sedimentThickness;
    }
    const double clampedArea = std::max(cellAreaSquareMeters, 1.0);
    return sedimentThickness + columns.soilRegolithMassKilograms[columnIndex] /
                                   (clampedArea * planetColumns::soilRegolithDensityKilogramsPerCubicMeter);
}

// Exact closed-form two-layer stratigraphic erosion depth integral: once a soft surficial sediment cover of thickness
// h_cover is stripped in time t_cover = h_cover / E_cover, the remaining interval (dt - t_cover) incises underlying
// crystalline basement strictly at basement erodibility (preventing large deep-time steps from overshooting thin mud).
[[nodiscard]] inline double integrateTwoLayerCoverOverBasementDepthMeters(
    double rawCoverRateDepthMeters, double coverThicknessMeters, double surfaceErodibilityMultiplier,
    double basementErodibilityMultiplier) noexcept {
    if (!(rawCoverRateDepthMeters > 0.0) || !(coverThicknessMeters > 0.0) ||
        rawCoverRateDepthMeters <= coverThicknessMeters ||
        !(surfaceErodibilityMultiplier > basementErodibilityMultiplier) || !(surfaceErodibilityMultiplier > 0.0)) {
        return rawCoverRateDepthMeters;
    }
    const double basementRatio = std::clamp(basementErodibilityMultiplier / surfaceErodibilityMultiplier, 0.0, 1.0);
    return coverThicknessMeters + (rawCoverRateDepthMeters - coverThicknessMeters) * basementRatio;
}

} // namespace derivean::simulation::columnErosion
