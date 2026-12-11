#pragma once

#include "crust-evolution/schema/CrustCellState.hpp"
#include "planetary-isostasy/schema/PlanetaryIsostasyCellState.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "tectonic-plates/schema/TectonicPlateCellState.hpp"

#include <nlohmann/json.hpp>

namespace derivean::application {

[[nodiscard]] inline nlohmann::json buildPlanetCellStateJson(
    const simulation::secularThermal::SecularThermalCellState& cell,
    const simulation::tectonicPlates::TectonicPlateCellState& plateCell,
    const simulation::crustEvolution::CrustCellState& crustCell,
    const simulation::planetaryIsostasy::PlanetaryIsostasyCellState& isostasyCell,
    double mantleEastVelocityMetersPerSecond, double mantleNorthVelocityMetersPerSecond,
    double plateEastVelocityMetersPerSecond, double plateNorthVelocityMetersPerSecond) {
    return nlohmann::json{
        {"mantlePotentialTemperatureKelvin", cell.mantlePotentialTemperatureKelvin},
        {"lowerMantlePotentialTemperatureKelvin", cell.lowerMantlePotentialTemperatureKelvin},
        {"mantleColumnEnthalpyJoulesPerSquareMeter", cell.mantleColumnEnthalpyJoulesPerSquareMeter},
        {"upperMantleColumnEnthalpyJoulesPerSquareMeter", cell.upperMantleColumnEnthalpyJoulesPerSquareMeter},
        {"lowerMantleColumnEnthalpyJoulesPerSquareMeter", cell.lowerMantleColumnEnthalpyJoulesPerSquareMeter},
        {"upperMantleColumnMassKilogramsPerSquareMeter", cell.upperMantleColumnMassKilogramsPerSquareMeter},
        {"upperMantleRadiogenicMassPerSquareMeter", cell.upperMantleRadiogenicMassPerSquareMeter},
        {"lowerMantleRadiogenicMassPerSquareMeter", cell.lowerMantleRadiogenicMassPerSquareMeter},
        {"surfaceTemperatureKelvin", cell.surfaceTemperatureKelvin},
        {"mantleMeltFraction", cell.mantleMeltFraction},
        {"geothermalHeatFluxWattsPerSquareMeter", cell.geothermalHeatFluxWattsPerSquareMeter},
        {"mantleToCrustHeatFluxWattsPerSquareMeter", cell.mantleToCrustHeatFluxWattsPerSquareMeter},
        {"coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter",
         cell.coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter},
        {"absorbedSolarFluxWattsPerSquareMeter", cell.absorbedSolarFluxWattsPerSquareMeter},
        {"outgoingLongwaveFluxWattsPerSquareMeter", cell.outgoingLongwaveFluxWattsPerSquareMeter},
        {"thermalLithosphereThicknessMeters", cell.thermalLithosphereThicknessMeters},
        {"mantleDynamicViscosityPascalSeconds", cell.mantleDynamicViscosityPascalSeconds},
        {"mantleConvectionPotentialPascals", cell.mantleConvectionPotentialPascals},
        {"mantleHorizontalVelocityMetersPerSecond",
         {
             cell.mantleHorizontalVelocityMetersPerSecond.coordinateX,
             cell.mantleHorizontalVelocityMetersPerSecond.coordinateY,
             cell.mantleHorizontalVelocityMetersPerSecond.coordinateZ,
         }},
        {"mantleHorizontalSpeedMetersPerSecond", cell.mantleHorizontalSpeedMetersPerSecond},
        {"mantleEastVelocityMetersPerSecond", mantleEastVelocityMetersPerSecond},
        {"mantleNorthVelocityMetersPerSecond", mantleNorthVelocityMetersPerSecond},
        {"mantleUpwellingVelocityMetersPerSecond", cell.mantleUpwellingVelocityMetersPerSecond},
        {"plateIdentifier", plateCell.plateIdentifier},
        {"lithosphereStressPascals", plateCell.lithosphereStressPascals},
        {"lithosphereYieldStrengthPascals", plateCell.lithosphereYieldStrengthPascals},
        {"lithosphereDamage", plateCell.lithosphereDamage},
        {"plateVelocityMetersPerSecond",
         {
             plateCell.plateVelocityMetersPerSecond.coordinateX,
             plateCell.plateVelocityMetersPerSecond.coordinateY,
             plateCell.plateVelocityMetersPerSecond.coordinateZ,
         }},
        {"plateSpeedMetersPerSecond", plateCell.plateSpeedMetersPerSecond},
        {"plateEastVelocityMetersPerSecond", plateEastVelocityMetersPerSecond},
        {"plateNorthVelocityMetersPerSecond", plateNorthVelocityMetersPerSecond},
        {"oceanicBasaltMassPerSquareMeter", crustCell.oceanicBasaltMassPerSquareMeter},
        {"continentalFelsicMassPerSquareMeter", crustCell.continentalFelsicMassPerSquareMeter},
        {"sedimentMassPerSquareMeter", crustCell.sedimentMassPerSquareMeter},
        {"lithosphereAgeSeconds", crustCell.lithosphereAgeSeconds},
        {"plateThermalAgeSeconds", crustCell.plateThermalAgeSeconds},
        {"crustThicknessMeters", crustCell.crustThicknessMeters},
        {"continentalCrustFraction", crustCell.continentalCrustFraction},
        {"meanCrustDensityKilogramsPerCubicMeter", crustCell.meanCrustDensityKilogramsPerCubicMeter},
        {"hotspotVolcanicFluxKilogramsPerSquareMeterSecond",
         crustCell.hotspotVolcanicFluxKilogramsPerSquareMeterSecond},
        {"arcMagmatismFluxKilogramsPerSquareMeterSecond", crustCell.arcMagmatismFluxKilogramsPerSquareMeterSecond},
        {"orogenicThickeningRateMetersPerSecond", crustCell.orogenicThickeningRateMetersPerSecond},
        {"crustColumnEnthalpyJoulesPerSquareMeter", crustCell.crustColumnEnthalpyJoulesPerSquareMeter},
        {"crustRadiogenicMassPerSquareMeter", crustCell.crustRadiogenicMassPerSquareMeter},
        {"crustMeanTemperatureKelvin", crustCell.crustMeanTemperatureKelvin},
        {"crustRadiogenicHeatFluxWattsPerSquareMeter", crustCell.crustRadiogenicHeatFluxWattsPerSquareMeter},
        {"slabCoolingHeatFluxWattsPerSquareMeter", crustCell.slabCoolingHeatFluxWattsPerSquareMeter},
        {"surfaceElevationMeters", isostasyCell.surfaceElevationMeters},
        {"equilibriumElevationMeters", isostasyCell.equilibriumElevationMeters},
        {"airyCrustalBuoyancyMeters", isostasyCell.airyCrustalBuoyancyMeters},
        {"thermalPrattSubsidenceMeters", isostasyCell.thermalPrattSubsidenceMeters},
        {"dynamicTopographyMeters", isostasyCell.dynamicTopographyMeters},
        {"trenchFlexureMeters", isostasyCell.trenchFlexureMeters},
        {"mohoDepthMeters", isostasyCell.mohoDepthMeters},
        {"isostaticAdjustmentRateMetersPerSecond", isostasyCell.isostaticAdjustmentRateMetersPerSecond},
    };
}

} // namespace derivean::application
