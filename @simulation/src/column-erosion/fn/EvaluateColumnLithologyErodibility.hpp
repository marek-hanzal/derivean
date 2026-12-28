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
    const auto& stratigraphy = columns.stratigraphy;
    if (columnIndex < stratigraphy.activeUnitCount.size() && !stratigraphy.layers.empty()) {
        const std::uint32_t activeCount =
            std::min(static_cast<std::uint32_t>(stratigraphy.activeUnitCount[columnIndex]),
                     static_cast<std::uint32_t>(stratigraphy.layers.size()));
        for (std::uint32_t reverseSlot = activeCount; reverseSlot > 0U; --reverseSlot) {
            const auto& layer = stratigraphy.layers[reverseSlot - 1U];
            const double mafic = std::max(0.0, layer.maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex]);
            const double felsic = std::max(0.0, layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex]);
            const double silicate = mafic + felsic;
            const double clastic = std::max(0.0, layer.coarseClasticMassPerAreaKilogramsPerSquareMeter[columnIndex]) +
                                   std::max(0.0, layer.fineClasticMassPerAreaKilogramsPerSquareMeter[columnIndex]);
            if (silicate > clastic + 1.0e-9 * std::max(silicate, 1.0)) {
                const double felsicFraction = std::clamp(felsic / silicate, 0.0, 1.0);
                return crystallineBasaltErodibilityFactor +
                       (crystallineFelsicErodibilityFactor - crystallineBasaltErodibilityFactor) * felsicFraction;
            }
        }
    }
    const double basaltMass = std::max(0.0, columns.basaltMassKilograms[columnIndex]);
    const double felsicMass = std::max(0.0, columns.felsicMassKilograms[columnIndex]);
    const double silicateMass = basaltMass + felsicMass;
    const double felsicFraction = silicateMass > 0.0 ? std::clamp(felsicMass / silicateMass, 0.0, 1.0) : 0.0;
    return crystallineBasaltErodibilityFactor +
           (crystallineFelsicErodibilityFactor - crystallineBasaltErodibilityFactor) * felsicFraction;
}

// Top-down cover-stripping lithology erodibility multiplier K_lith (Stock & Montgomery 1999; Sklar & Dietrich 2001):
// reads exposed surface horizon fractions and cementation directly from authoritative
// columns.stratigraphy.exposedSurface so stripping soft cover immediately exhumes stiff lithified strata or crystalline
// basement beneath.
[[nodiscard]] inline double evaluateColumnLithologyErodibilityMultiplier(
    const planetColumns::PlanetColumns& columns, std::size_t columnIndex, double cellAreaSquareMeters,
    double netRunoffMetersPerSecond, double carbonDioxidePartialPressurePascals,
    double coverFullMaskDepthMeters = lithologyCoverFullMaskThicknessMeters) noexcept {
    const double clampedArea = std::max(cellAreaSquareMeters, 1.0);
    const double basementErodibility = evaluateCrystallineBasementErodibilityMultiplier(columns, columnIndex);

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

    const double soilThickness =
        (columnIndex < columns.soilRegolithMassKilograms.size() && columns.soilRegolithMassKilograms[columnIndex] > 0.0)
            ? (columns.soilRegolithMassKilograms[columnIndex] /
               (clampedArea * planetColumns::soilRegolithDensityKilogramsPerCubicMeter))
            : 0.0;

    const auto& exposed = columns.stratigraphy.exposedSurface;
    if (columnIndex < exposed.exposedThicknessMeters.size() && exposed.exposedThicknessMeters[columnIndex] > 0.0F) {
        const double exposedMafic =
            std::clamp(static_cast<double>(exposed.exposedCrystallineMaficFraction[columnIndex]), 0.0, 1.0);
        const double exposedFelsic =
            std::clamp(static_cast<double>(exposed.exposedCrystallineFelsicFraction[columnIndex]), 0.0, 1.0);
        const double exposedCoarse =
            std::clamp(static_cast<double>(exposed.exposedCoarseClasticFraction[columnIndex]), 0.0, 1.0);
        const double exposedFine =
            std::clamp(static_cast<double>(exposed.exposedFineClasticFraction[columnIndex]), 0.0, 1.0);
        const double exposedCarbonate =
            std::clamp(static_cast<double>(exposed.exposedCarbonateFraction[columnIndex]), 0.0, 1.0);
        const double exposedEvaporite =
            std::clamp(static_cast<double>(exposed.exposedEvaporiteFraction[columnIndex]), 0.0, 1.0);
        const double exposedSum =
            exposedMafic + exposedFelsic + exposedCoarse + exposedFine + exposedCarbonate + exposedEvaporite;
        if (exposedSum > 0.0) {
            const double cementation =
                std::clamp(static_cast<double>(exposed.exposedCementationFraction[columnIndex]), 0.0, 1.0);
            const double coarseErodibility = unlithifiedCoarseSiliciclasticErodibilityFactor * (1.0 - cementation) +
                                             lithifiedSandstoneErodibilityFactor * cementation;
            const double fineErodibility = unlithifiedFineSiliciclasticErodibilityFactor * (1.0 - cementation) +
                                           lithifiedShaleErodibilityFactor * cementation;
            const double exposedRockErodibility =
                (exposedMafic * crystallineBasaltErodibilityFactor +
                 exposedFelsic * crystallineFelsicErodibilityFactor + exposedCoarse * coarseErodibility +
                 exposedFine * fineErodibility + exposedCarbonate * carbonateErodibility +
                 exposedEvaporite * unlithifiedFineSiliciclasticErodibilityFactor) /
                exposedSum;
            if (!(soilThickness > 0.0)) {
                return exposedRockErodibility;
            }
            const double soilMask = std::clamp(soilThickness / std::max(coverFullMaskDepthMeters, 1.0), 0.0, 1.0);
            return exposedRockErodibility * (1.0 - soilMask) + unlithifiedSoilRegolithErodibilityFactor * soilMask;
        }
    }

    const double coarseThickness = std::max(0.0, columns.coarseSiliciclasticMassKilograms[columnIndex]) /
                                   (clampedArea * planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter);
    const double fineThickness = std::max(0.0, columns.fineSiliciclasticMassKilograms[columnIndex]) /
                                 (clampedArea * planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter);
    const double carbonateMass = planetColumns::computeStoichiometricCarbonateMassKilograms(
        columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]);
    const double carbonateThickness =
        carbonateMass / (clampedArea * planetColumns::carbonateRockDensityKilogramsPerCubicMeter);
    const double coverThickness = coarseThickness + fineThickness + carbonateThickness + soilThickness;
    if (!(coverThickness > 0.0)) {
        return basementErodibility;
    }

    const double lithification = std::clamp(columns.sedimentLithificationFraction[columnIndex], 0.0, 1.0);
    const double coarseErodibility = unlithifiedCoarseSiliciclasticErodibilityFactor * (1.0 - lithification) +
                                     lithifiedSandstoneErodibilityFactor * lithification;
    const double fineErodibility = unlithifiedFineSiliciclasticErodibilityFactor * (1.0 - lithification) +
                                   lithifiedShaleErodibilityFactor * lithification;
    const double coverErodibility =
        (coarseThickness * coarseErodibility + fineThickness * fineErodibility +
         carbonateThickness * carbonateErodibility + soilThickness * unlithifiedSoilRegolithErodibilityFactor) /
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
