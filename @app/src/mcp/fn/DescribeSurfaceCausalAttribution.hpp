#pragma once

#include "planet-view/schema/SurfaceCausalAttribution.hpp"

#include <nlohmann/json.hpp>

namespace derivean::application {

[[nodiscard]] inline nlohmann::json describeSurfaceCausalAttribution(
    const engine::planetView::SurfaceCausalAttribution& attribution) {
    return {
        {"elevationAndStructure",
         {
             {"macroElevationMeters", attribution.macroElevationMeters},
             {"flexuralDeflectionMeters", attribution.flexuralDeflectionMeters},
             {"multiscaleReliefDeltaMeters", attribution.multiscaleReliefDeltaMeters},
             {"tectonicReliefDeltaMeters", attribution.tectonicReliefDeltaMeters},
             {"fluvialReliefDeltaMeters", attribution.fluvialReliefDeltaMeters},
             {"glacialVolcanicReliefDeltaMeters", attribution.glacialVolcanicReliefDeltaMeters},
             {"coastalAeolianReliefDeltaMeters", attribution.coastalAeolianReliefDeltaMeters},
             {"crustAgeSeconds", attribution.crustAgeSeconds},
             {"lithosphereThicknessMeters", attribution.lithosphereThicknessMeters},
             {"cratonicKeelThicknessMeters", attribution.cratonicKeelThicknessMeters},
             {"brittleDamage", attribution.brittleDamage},
             {"strainRatePerSecond", attribution.strainRatePerSecond},
             {"signedConvergencePerSecond", attribution.signedConvergencePerSecond},
             {"plateSpeedMetersPerSecond", attribution.plateSpeedMetersPerSecond},
             {"slabPullLoadKilogramsPerSquareMeter", attribution.slabPullLoadKilogramsPerSquareMeter},
         }},
        {"lithologyAndProvenance",
         {
             {"coarseSiliciclasticThicknessMeters", attribution.coarseSiliciclasticThicknessMeters},
             {"fineSiliciclasticThicknessMeters", attribution.fineSiliciclasticThicknessMeters},
             {"carbonateThicknessMeters", attribution.carbonateThicknessMeters},
             {"biogenicCarbonateThicknessMeters", attribution.biogenicCarbonateThicknessMeters},
             {"evaporiteThicknessMeters", attribution.evaporiteThicknessMeters},
             {"sedimentLithificationFraction", attribution.sedimentLithificationFraction},
             {"maficVolcanicEdificeThicknessMeters", attribution.maficVolcanicEdificeThicknessMeters},
             {"felsicVolcanicEdificeThicknessMeters", attribution.felsicVolcanicEdificeThicknessMeters},
             {"glacialErosionDepthMeters", attribution.glacialErosionDepthMeters},
             {"impactFluencePerSquareKilometer", attribution.impactFluencePerSquareKilometer},
             {"impactBurialDepthMeters", attribution.impactBurialDepthMeters},
         }},
        {"hydrosphereClimateAndTransport",
         {
             {"waterDepthMeters", attribution.waterDepthMeters},
             {"surfaceIceFraction", attribution.surfaceIceFraction},
             {"grossPrecipitationMetersPerSecond", attribution.grossPrecipitationMetersPerSecond},
             {"potentialEvaporationMetersPerSecond", attribution.potentialEvaporationMetersPerSecond},
             {"budykoAridityIndex", attribution.budykoAridityIndex},
             {"runoffDischargeCubicMetersPerSecond", attribution.runoffDischargeCubicMetersPerSecond},
             {"equilibriumSnowIceFraction", attribution.equilibriumSnowIceFraction},
             {"equilibriumGlacierFraction", attribution.equilibriumGlacierFraction},
             {"significantWaveHeightMeters", attribution.significantWaveHeightMeters},
             {"windSpeedTenMetersPerSecond", attribution.windSpeedTenMetersPerSecond},
             {"windEastMetersPerSecond", attribution.windEastMetersPerSecond},
             {"windNorthMetersPerSecond", attribution.windNorthMetersPerSecond},
             {"oceanVelocityEastMetersPerSecond", attribution.oceanVelocityEastMetersPerSecond},
             {"oceanVelocityNorthMetersPerSecond", attribution.oceanVelocityNorthMetersPerSecond},
             {"ekmanUpwellingVelocityMetersPerSecond", attribution.ekmanUpwellingVelocityMetersPerSecond},
             {"oceanHeatConvergenceWattsPerSquareMeter", attribution.oceanHeatConvergenceWattsPerSquareMeter},
             {"sandAccumulationPotential", attribution.sandAccumulationPotential},
             {"deflationLagPotential", attribution.deflationLagPotential},
             {"oxygenPartialPressurePascals", attribution.oxygenPartialPressurePascals},
             {"ozoneColumnDobsonUnits", attribution.ozoneColumnDobsonUnits},
             {"buriedOrganicCarbonMassKilograms", attribution.buriedOrganicCarbonMassKilograms},
             {"crustalOxidizedOxygenMassKilograms", attribution.crustalOxidizedOxygenMassKilograms},
             {"soilThicknessMeters", attribution.soilThicknessMeters},
             {"vegetationBiomassKilogramsPerSquareMeter", attribution.vegetationBiomassKilogramsPerSquareMeter},
             {"leafAreaIndex", attribution.leafAreaIndex},
             {"canopyCoverFraction", attribution.canopyCoverFraction},
         }},
        {"surfaceReconstructionDrivers",
         {
             {"canyonWallExposure", attribution.canyonWallExposure},
             {"seaCliffExposureWeight", attribution.seaCliffExposureWeight},
             {"duneSandWeight", attribution.duneSandWeight},
             {"glacialCirqueWallWeight", attribution.glacialCirqueWallWeight},
             {"glacialMoraineWeight", attribution.glacialMoraineWeight},
             {"volcanicConeWeight", attribution.volcanicConeWeight},
             {"volcanicCalderaWeight", attribution.volcanicCalderaWeight},
             {"exposedBedrockBoost", attribution.exposedBedrockBoost},
             {"matteAlbedoRgb",
              {attribution.matteAlbedoRed, attribution.matteAlbedoGreen, attribution.matteAlbedoBlue}},
             {"surfaceRoughness", attribution.surfaceRoughness},
             {"surfaceWetness", attribution.surfaceWetness},
             {"snowIceCover", attribution.snowIceCover},
             {"exposedBedrockStrata", attribution.exposedBedrockStrata},
             {"sandstoneRockCityWeight", attribution.sandstoneRockCityWeight},
             {"karstTowerWeight", attribution.karstTowerWeight},
             {"seaCliffArchWeight", attribution.seaCliffArchWeight},
         }},
    };
}

} // namespace derivean::application
