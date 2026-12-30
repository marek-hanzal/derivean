#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalElevationAboveSeaLevel.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline double computeRepresentativeColumnScore(const WorldArchetypeContext& worldContext,
                                                             const RegionalArchetypeWeights& regionalWeights) noexcept {
    const double primaryWeight =
        static_cast<double>(regionalWeights.weights[archetypeIdentifierIndex(regionalWeights.primaryIdentifier)]);
    switch (regionalWeights.primaryIdentifier) {
    case ArchetypeIdentifier::MoltenSilicateOcean:
        return 2.0 * primaryWeight + sanitizeClampedUnitDouble(worldContext.surfaceLiquidFraction) +
               std::max(0.0, sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, 0.0) -
                                 minimumMoltenSurfaceTemperatureKelvin) /
                   2'000.0;
    case ArchetypeIdentifier::LiquidWaterOcean:
        return 2.0 * primaryWeight + 0.25 * std::log1p(sanitizeNonNegativeDouble(worldContext.waterDepthMeters)) +
               0.35 * sanitizeClampedUnitDouble(worldContext.surfaceIceFraction) +
               0.50 * sanitizeClampedUnitDouble(worldContext.biogenicCarbonateFraction);
    case ArchetypeIdentifier::OrogenicFoldBelt:
        return 2.0 * primaryWeight +
               1.60 * std::clamp(computeElevationAboveSeaLevelMeters(worldContext) / 3'500.0, 0.0, 2.5) +
               0.85 * std::min(sanitizeNonNegativeDouble(worldContext.localSlopeGradient) * 20.0, 2.0) +
               0.75 * std::clamp(sanitizeNonNegativeDouble(worldContext.crustalTotalThicknessMeters) / 50'000.0, 0.0,
                                 1.5) +
               0.65 * sanitizeClampedUnitDouble(worldContext.brittleDamage);
    case ArchetypeIdentifier::StratifiedFluvialIncision: {
        const double sedimentThicknessMeters =
            sanitizeNonNegativeDouble(worldContext.coarseSiliciclasticThicknessMeters) +
            sanitizeNonNegativeDouble(worldContext.fineSiliciclasticThicknessMeters) +
            sanitizeNonNegativeDouble(worldContext.carbonateThicknessMeters);
        const double elevationAboveSeaLevelMeters = computeElevationAboveSeaLevelMeters(worldContext);
        const double elevationScore =
            evaluateHermiteSmoothStep(150.0, 1'100.0, elevationAboveSeaLevelMeters) *
            (1.0 - 0.35 * evaluateHermiteSmoothStep(1'400.0, 2'000.0, elevationAboveSeaLevelMeters));
        const double aridityRunoffScore =
            0.55 * std::clamp(sanitizeNonNegativeDouble(worldContext.budykoAridityIndex) / 2.5, 0.0, 1.2) +
            0.45 * std::clamp(std::log1p(sanitizeNonNegativeDouble(worldContext.runoffDischargeCubicMetersPerSecond)) /
                                  5.0,
                              0.0, 1.2);
        return 2.0 * primaryWeight + 1.45 * std::clamp(sedimentThicknessMeters / 220.0, 0.0, 1.8) +
               0.95 * sanitizeClampedUnitDouble(worldContext.sedimentLithificationFraction) + 0.85 * elevationScore +
               0.65 * aridityRunoffScore;
    }
    case ArchetypeIdentifier::GlacialCryosphereTrough: {
        const double temperature =
            sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
        const double elevationAboveSeaLevelMeters = computeElevationAboveSeaLevelMeters(worldContext);
        const double elevationScore =
            evaluateHermiteSmoothStep(0.0, 450.0, elevationAboveSeaLevelMeters) *
            (1.0 - 0.35 * evaluateHermiteSmoothStep(2'400.0, 3'600.0, elevationAboveSeaLevelMeters));
        const double snowScore = std::clamp(
            std::log1p(sanitizeNonNegativeDouble(worldContext.snowMassKilogramsPerSquareMeter)) / 10.0, 0.0, 1.4);
        const double erosionScore =
            std::clamp(sanitizeNonNegativeDouble(worldContext.glacialErosionDepthMeters) / 220.0, 0.0, 1.8);
        return 2.0 * primaryWeight + 1.50 * erosionScore +
               1.10 * sanitizeClampedUnitDouble(worldContext.surfaceIceFraction) + 0.75 * snowScore +
               0.70 * (1.0 - evaluateHermiteSmoothStep(238.0, 272.0, temperature)) + 0.55 * elevationScore;
    }
    case ArchetypeIdentifier::JointedArenitePillarField: {
        const double coarseThicknessMeters = sanitizeNonNegativeDouble(worldContext.coarseSiliciclasticThicknessMeters);
        const double totalSedimentMeters = coarseThicknessMeters +
                                           sanitizeNonNegativeDouble(worldContext.fineSiliciclasticThicknessMeters) +
                                           sanitizeNonNegativeDouble(worldContext.carbonateThicknessMeters);
        const double coarseDominanceFraction = coarseThicknessMeters / std::max(totalSedimentMeters, 1.0e-6);
        const double lithificationFraction = sanitizeClampedUnitDouble(worldContext.sedimentLithificationFraction);
        const double brittleDamageFraction = sanitizeClampedUnitDouble(worldContext.brittleDamage);
        const double elevationAboveSeaLevelMeters = computeElevationAboveSeaLevelMeters(worldContext);
        const double tablelandElevationScore =
            evaluateHermiteSmoothStep(80.0, 450.0, elevationAboveSeaLevelMeters) *
            (1.0 - 0.30 * evaluateHermiteSmoothStep(1'100.0, 1'550.0, elevationAboveSeaLevelMeters));
        return 2.0 * primaryWeight + 1.45 * std::clamp(coarseThicknessMeters / 160.0, 0.0, 1.8) +
               0.95 * coarseDominanceFraction + 0.90 * lithificationFraction +
               0.85 * std::clamp(brittleDamageFraction / 0.25, 0.0, 1.4) + 0.45 * tablelandElevationScore;
    }
    case ArchetypeIdentifier::CarbonateCascadeTerrace: {
        const double carbonateThicknessMeters = sanitizeNonNegativeDouble(worldContext.carbonateThicknessMeters);
        const double carbonateFraction = sanitizeClampedUnitDouble(worldContext.carbonateFraction);
        const double poreMoistureFraction = sanitizeClampedUnitDouble(worldContext.poreMoistureFraction);
        const double runoffScore = std::clamp(
            std::log1p(sanitizeNonNegativeDouble(worldContext.runoffDischargeCubicMetersPerSecond)) / 4.8, 0.0, 1.4);
        const double localSlope = sanitizeNonNegativeDouble(worldContext.localSlopeGradient);
        const double moderateSlopeScore = evaluateHermiteSmoothStep(0.005, 0.04, localSlope) *
                                          (1.0 - 0.45 * evaluateHermiteSmoothStep(0.14, 0.30, localSlope));
        return 2.0 * primaryWeight + 1.40 * std::clamp(carbonateThicknessMeters / 120.0, 0.0, 1.8) +
               0.95 * carbonateFraction + 1.05 * poreMoistureFraction + 0.85 * runoffScore + 0.55 * moderateSlopeScore;
    }
    case ArchetypeIdentifier::HumusCanopyFloor: {
        const double vegetationCarbon = sanitizeNonNegativeDouble(worldContext.vegetationCarbonKilogramsPerSquareMeter);
        const double soilThicknessMeters = sanitizeNonNegativeDouble(worldContext.soilThicknessMeters);
        const double budykoAridityIndex = sanitizeFiniteDouble(worldContext.budykoAridityIndex, 1.0);
        const double runoffScore = std::clamp(
            std::log1p(sanitizeNonNegativeDouble(worldContext.runoffDischargeCubicMetersPerSecond)) / 4.5, 0.0, 1.3);
        const double localSlope = sanitizeNonNegativeDouble(worldContext.localSlopeGradient);
        const double rollingSlopeScore = 1.0 - evaluateHermiteSmoothStep(0.10, 0.28, localSlope);
        const double elevationAboveSeaLevelMeters = computeElevationAboveSeaLevelMeters(worldContext);
        const double lowlandFoothillScore =
            evaluateHermiteSmoothStep(40.0, 260.0, elevationAboveSeaLevelMeters) *
            (1.0 - 0.45 * evaluateHermiteSmoothStep(900.0, 1'450.0, elevationAboveSeaLevelMeters));
        return 2.0 * primaryWeight + 1.45 * std::clamp(vegetationCarbon / 3.5, 0.0, 1.8) +
               1.05 * std::clamp(soilThicknessMeters / 1.2, 0.0, 1.5) +
               0.85 * (1.0 - evaluateHermiteSmoothStep(0.55, 1.75, budykoAridityIndex)) + 0.65 * runoffScore +
               0.55 * rollingSlopeScore + 0.35 * lowlandFoothillScore;
    }
    case ArchetypeIdentifier::BolideImpactField: {
        const double brittleDamage = sanitizeClampedUnitDouble(worldContext.brittleDamage);
        const double poreMoisture = sanitizeClampedUnitDouble(worldContext.poreMoistureFraction);
        const double vegetationCarbon = sanitizeNonNegativeDouble(worldContext.vegetationCarbonKilogramsPerSquareMeter);
        const double elevationAboveSeaLevelMeters = computeElevationAboveSeaLevelMeters(worldContext);
        const double highlandScore =
            evaluateHermiteSmoothStep(80.0, 460.0, elevationAboveSeaLevelMeters) *
            (1.0 - 0.35 * evaluateHermiteSmoothStep(1'050.0, 1'550.0, elevationAboveSeaLevelMeters));
        return 2.0 * primaryWeight + 1.75 * brittleDamage + 0.70 * (1.0 - poreMoisture) +
               0.50 * (1.0 - evaluateHermiteSmoothStep(0.0, 0.20, vegetationCarbon)) + 0.60 * highlandScore;
    }
    case ArchetypeIdentifier::Fallback:
        return 2.0 * primaryWeight +
               std::min(std::abs(computeElevationAboveSeaLevelMeters(worldContext)) / 4'000.0, 1.0) +
               0.50 * std::min(sanitizeNonNegativeDouble(worldContext.localSlopeGradient), 2.0);
    }
    return primaryWeight;
}

} // namespace derivean::engine::terrainArchetypes::detail
