// Cohesive per-column invariant validator (267 lines): verifies finite non-negative conserved masses, stratigraphy
// sub-partition bounds, enthalpy-temperature agreement, and impact-catalog bounds for one Voronoi column.
#include "planet-columns/fn/PlanetColumnBalanceInternal.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::planetColumns::detail {

bool isValidColumnAtIndex(const PlanetColumns& columns, std::size_t columnIndex) noexcept {
    const auto& catalog = columns.impactCraters;
    if (!isValidImpactHistoryTrack(catalog.cellImpactHistoryTracks[columnIndex])) {
        return false;
    }
    if (!catalog.cellMesoscaleBandFluencePerSquareKilometer.empty()) {
        const float referenceFluence = catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[columnIndex];
        if (!std::isfinite(referenceFluence) || referenceFluence < 0.0F) {
            return false;
        }
        const auto& bandFluences = catalog.cellMesoscaleBandFluencePerSquareKilometer[columnIndex];
        const auto& bandTracks = catalog.cellMesoscaleBandHistoryTracks[columnIndex];
        for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
            if (!std::isfinite(bandFluences[bandIndex]) || bandFluences[bandIndex] < 0.0F ||
                !isValidImpactHistoryTrack(bandTracks[bandIndex])) {
                return false;
            }
        }
    }
    const double originX = static_cast<double>(catalog.cellMaterialOriginX[columnIndex]);
    const double originY = static_cast<double>(catalog.cellMaterialOriginY[columnIndex]);
    const double originZ = static_cast<double>(catalog.cellMaterialOriginZ[columnIndex]);
    const double materialOriginLengthSquared = originX * originX + originY * originY + originZ * originZ;
    if (!std::isfinite(originX) || !std::isfinite(originY) || !std::isfinite(originZ) ||
        !(materialOriginLengthSquared >= 0.98 && materialOriginLengthSquared <= 1.02)) {
        return false;
    }

    const double silicateCrustMassKilograms =
        columns.basaltMassKilograms[columnIndex] + columns.felsicMassKilograms[columnIndex];
    const double siliciclasticSubPartitionLimitKilograms =
        silicateCrustMassKilograms + 1.0e-9 * std::max(silicateCrustMassKilograms, 1.0);
    const double crustCarbonateMassKilograms = columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex];
    const double biogenicCarbonateLimitKilograms =
        crustCarbonateMassKilograms + 1.0e-9 * std::max(crustCarbonateMassKilograms, 1.0);
    const bool fieldsValid =
        std::isfinite(columns.mantleMassKilograms[columnIndex]) && (columns.mantleMassKilograms[columnIndex] > 0.0) &&
        std::isfinite(columns.basaltMassKilograms[columnIndex]) && columns.basaltMassKilograms[columnIndex] >= 0.0 &&
        std::isfinite(columns.felsicMassKilograms[columnIndex]) && columns.felsicMassKilograms[columnIndex] >= 0.0 &&
        std::isfinite(columns.coarseSiliciclasticMassKilograms[columnIndex]) &&
        columns.coarseSiliciclasticMassKilograms[columnIndex] >= 0.0 &&
        std::isfinite(columns.fineSiliciclasticMassKilograms[columnIndex]) &&
        columns.fineSiliciclasticMassKilograms[columnIndex] >= 0.0 &&
        std::isfinite(columns.soilRegolithMassKilograms[columnIndex]) &&
        columns.soilRegolithMassKilograms[columnIndex] >= 0.0 &&
        (columns.coarseSiliciclasticMassKilograms[columnIndex] + columns.fineSiliciclasticMassKilograms[columnIndex] +
         columns.soilRegolithMassKilograms[columnIndex]) <= siliciclasticSubPartitionLimitKilograms &&
        std::isfinite(columns.vegetationCarbonMassKilograms[columnIndex]) &&
        columns.vegetationCarbonMassKilograms[columnIndex] >= 0.0 && std::isfinite(crustCarbonateMassKilograms) &&
        crustCarbonateMassKilograms >= 0.0 &&
        std::isfinite(columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex]) &&
        columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] >= 0.0 &&
        columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] <= biogenicCarbonateLimitKilograms &&
        std::isfinite(columns.evaporiteThicknessMeters[columnIndex]) &&
        columns.evaporiteThicknessMeters[columnIndex] >= 0.0 &&
        columns.evaporiteThicknessMeters[columnIndex] <= maximumEvaporiteThicknessMeters &&
        std::isfinite(columns.sedimentLithificationFraction[columnIndex]) &&
        columns.sedimentLithificationFraction[columnIndex] >= 0.0 &&
        columns.sedimentLithificationFraction[columnIndex] <= 1.0 &&
        std::isfinite(columns.maficVolcanicEdificeThicknessMeters[columnIndex]) &&
        columns.maficVolcanicEdificeThicknessMeters[columnIndex] >= 0.0 &&
        columns.maficVolcanicEdificeThicknessMeters[columnIndex] <= maximumVolcanicEdificeThicknessMeters &&
        std::isfinite(columns.felsicVolcanicEdificeThicknessMeters[columnIndex]) &&
        columns.felsicVolcanicEdificeThicknessMeters[columnIndex] >= 0.0 &&
        columns.felsicVolcanicEdificeThicknessMeters[columnIndex] <= maximumVolcanicEdificeThicknessMeters &&
        std::isfinite(columns.glacialErosionDepthMeters[columnIndex]) &&
        columns.glacialErosionDepthMeters[columnIndex] >= 0.0 &&
        columns.glacialErosionDepthMeters[columnIndex] <= maximumGlacialErosionDepthMeters &&
        std::isfinite(columns.surfaceIronMassKilograms[columnIndex]) &&
        columns.surfaceIronMassKilograms[columnIndex] >= 0.0 &&
        std::isfinite(columns.crustalPoreFluidMassKilograms[columnIndex]) &&
        columns.crustalPoreFluidMassKilograms[columnIndex] >= 0.0 &&
        std::isfinite(columns.crustalTotalThicknessMeters[columnIndex]) &&
        columns.crustalTotalThicknessMeters[columnIndex] >= 0.0 &&
        std::isfinite(columns.crustalTotalMassPerAreaKilogramsPerSquareMeter[columnIndex]) &&
        columns.crustalTotalMassPerAreaKilogramsPerSquareMeter[columnIndex] >= 0.0 &&
        std::isfinite(columns.crustalAiryElevationMeters[columnIndex]) &&
        std::isfinite(columns.crustalHydrostaticMomentKilogramsPerMeter[columnIndex]) &&
        columns.crustalHydrostaticMomentKilogramsPerMeter[columnIndex] >= 0.0 &&
        std::isfinite(columns.crustalThermalResistanceSquareMeterKelvinPerWatt[columnIndex]) &&
        columns.crustalThermalResistanceSquareMeterKelvinPerWatt[columnIndex] >= 0.0 &&
        std::isfinite(columns.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt[columnIndex]) &&
        columns.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt[columnIndex] >= 0.0 &&
        std::isfinite(columns.waterMassKilograms[columnIndex]) && columns.waterMassKilograms[columnIndex] >= 0.0 &&
        std::isfinite(columns.surfaceIceMassKilograms[columnIndex]) &&
        columns.surfaceIceMassKilograms[columnIndex] >= 0.0 &&
        (columns.waterMassKilograms[columnIndex] == 0.0 ||
         columns.surfaceIceMassKilograms[columnIndex] <= columns.waterMassKilograms[columnIndex]) &&
        std::isfinite(columns.surfaceIceFraction[columnIndex]) && columns.surfaceIceFraction[columnIndex] >= 0.0 &&
        columns.surfaceIceFraction[columnIndex] <= 1.0 &&
        ((columns.surfaceIceMassKilograms[columnIndex] > 0.0) == (columns.surfaceIceFraction[columnIndex] > 0.0)) &&
        std::isfinite(columns.mantleTemperatureKelvin[columnIndex]) &&
        (columns.mantleTemperatureKelvin[columnIndex] > 0.0) &&
        std::isfinite(columns.crustTemperatureKelvin[columnIndex]) &&
        (columns.crustTemperatureKelvin[columnIndex] > 0.0) &&
        std::isfinite(columns.surfaceTemperatureKelvin[columnIndex]) &&
        (columns.surfaceTemperatureKelvin[columnIndex] > 0.0) &&
        std::isfinite(columns.mantleInternalEnergyJoules[columnIndex]) &&
        columns.mantleInternalEnergyJoules[columnIndex] >= 0.0 &&
        std::isfinite(columns.crustInternalEnergyJoules[columnIndex]) &&
        columns.crustInternalEnergyJoules[columnIndex] >= 0.0 &&
        std::isfinite(columns.surfaceHeatFluxWattsPerSquareMeter[columnIndex]) &&
        std::isfinite(columns.basalHeatFluxWattsPerSquareMeter[columnIndex]) &&
        std::isfinite(columns.lithosphereThicknessMeters[columnIndex]) &&
        (columns.lithosphereThicknessMeters[columnIndex] > 0.0) &&
        std::isfinite(columns.basaltThicknessMeters[columnIndex]) &&
        columns.basaltThicknessMeters[columnIndex] >= 0.0 &&
        std::isfinite(columns.felsicThicknessMeters[columnIndex]) &&
        columns.felsicThicknessMeters[columnIndex] >= 0.0 && std::isfinite(columns.elevationMeters[columnIndex]) &&
        std::isfinite(columns.cratonicKeelThicknessMeters[columnIndex]) &&
        columns.cratonicKeelThicknessMeters[columnIndex] >= 0.0 &&
        std::isfinite(columns.crustAgeSeconds[columnIndex]) && columns.crustAgeSeconds[columnIndex] >= 0.0 &&
        std::isfinite(columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex]) &&
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] >= 0.0 &&
        std::isfinite(columns.flexuralDeflectionMeters[columnIndex]) &&
        std::isfinite(columns.brittleDamage[columnIndex]) && columns.brittleDamage[columnIndex] >= 0.0 &&
        columns.brittleDamage[columnIndex] <= maximumBrittleDamageValue &&
        std::isfinite(columns.lithosphereFabric[columnIndex]) && columns.lithosphereFabric[columnIndex] >= -1.0 &&
        columns.lithosphereFabric[columnIndex] <= 1.0 && std::isfinite(columns.strainRatePerSecond[columnIndex]) &&
        columns.strainRatePerSecond[columnIndex] >= 0.0 &&
        std::isfinite(columns.slabPullLoadKilogramsPerSquareMeter[columnIndex]) &&
        columns.slabPullLoadKilogramsPerSquareMeter[columnIndex] >= 0.0 &&
        std::isfinite(columns.slabPullForceNewtonsPerMeter[columnIndex]) &&
        columns.slabPullForceNewtonsPerMeter[columnIndex] >= 0.0 &&
        std::isfinite(columns.slabPullDirectionEast[columnIndex]) &&
        std::isfinite(columns.slabPullDirectionNorth[columnIndex]) &&
        std::isfinite(columns.plateVelocityEastMetersPerSecond[columnIndex]) &&
        std::isfinite(columns.plateVelocityNorthMetersPerSecond[columnIndex]) &&
        std::isfinite(columns.mantleBuoyancyPotentialKelvin[columnIndex]) &&
        std::isfinite(columns.climatePotentialTemperatureWarmStartKelvin[columnIndex]) &&
        columns.climatePotentialTemperatureWarmStartKelvin[columnIndex] >= 0.0F &&
        std::isfinite(columns.oceanStreamfunctionWarmStartCubicMetersPerSecond[columnIndex]) &&
        std::isfinite(columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter[columnIndex]) &&
        columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter[columnIndex] >= 0.0F &&
        std::isfinite(columns.mantleVelocityEastMetersPerSecond[columnIndex]) &&
        std::isfinite(columns.mantleVelocityNorthMetersPerSecond[columnIndex]) &&
        std::isfinite(columns.surfaceLiquidFraction[columnIndex]) &&
        columns.surfaceLiquidFraction[columnIndex] >= 0.0 && columns.surfaceLiquidFraction[columnIndex] <= 1.0 &&
        std::isfinite(catalog.cellImpactFluencePerSquareKilometer[columnIndex]) &&
        catalog.cellImpactFluencePerSquareKilometer[columnIndex] >= 0.0F &&
        std::isfinite(catalog.cellImpactBurialDepthMeters[columnIndex]) &&
        catalog.cellImpactBurialDepthMeters[columnIndex] >= 0.0F &&
        std::isfinite(catalog.cellImpactDegradation[columnIndex]) &&
        catalog.cellImpactDegradation[columnIndex] >= 0.0F && catalog.cellImpactDegradation[columnIndex] <= 1.0F;
    if (!fieldsValid) {
        return false;
    }

    // Verify authoritative ColumnStratigraphy horizons are physically valid and close exactly with derived 2D arrays.
    const auto& stratigraphy = columns.stratigraphy;
    const std::uint32_t activeCount = static_cast<std::uint32_t>(stratigraphy.activeUnitCount[columnIndex]);
    if (activeCount > stratigraphy.layers.size() ||
        activeCount > columnStratigraphy::maximumStratigraphicUnitsPerColumn) {
        return false;
    }
    double sumMafic = 0.0;
    double sumFelsic = 0.0;
    double sumCoarse = 0.0;
    double sumFine = 0.0;
    double sumCarbonate = 0.0;
    double sumEvaporite = 0.0;
    double sumIron = 0.0;
    double sumPoreFluid = 0.0;
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
        const auto& layer = stratigraphy.layers[unitIndex];
        const double mafic = layer.maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const double felsic = layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const double coarse = layer.coarseClasticMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const double fine = layer.fineClasticMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const double carbonate = layer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const double evaporite = layer.evaporiteMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const double iron = layer.surfaceIronMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const double poreFluid = layer.poreFluidMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const float porosity = layer.porosityFraction[columnIndex];
        const float cementation = layer.cementationFraction[columnIndex];
        if (!std::isfinite(mafic) || mafic < 0.0 || !std::isfinite(felsic) || felsic < 0.0 || !std::isfinite(coarse) ||
            coarse < 0.0 || !std::isfinite(fine) || fine < 0.0 || !std::isfinite(carbonate) || carbonate < 0.0 ||
            !std::isfinite(evaporite) || evaporite < 0.0 || !std::isfinite(iron) || iron < 0.0 ||
            !std::isfinite(poreFluid) || poreFluid < 0.0 || !std::isfinite(porosity) || porosity < 0.0F ||
            porosity > columnStratigraphy::maximumStratigraphicPorosityFraction + 1.0e-5F ||
            !std::isfinite(cementation) || cementation < 0.0F || cementation > 1.0F ||
            (coarse + fine) > (mafic + felsic) + 1.0e-9 * std::max(mafic + felsic, 1.0)) {
            return false;
        }
        sumMafic += mafic;
        sumFelsic += felsic;
        sumCoarse += coarse;
        sumFine += fine;
        sumCarbonate += carbonate;
        sumEvaporite += evaporite;
        sumIron += iron;
        sumPoreFluid += poreFluid;
    }
    const double cellArea = std::max(columns.grid->cellAreasSquareMeters[columnIndex], 1.0);
    const auto matchesDerived = [cellArea](double arealSum, double derivedMass) noexcept {
        const double expected = arealSum * cellArea;
        return std::abs(expected - derivedMass) <= 1.0e-9 * std::max({expected, derivedMass, 1.0});
    };
    const double expectedEvaporiteThickness =
        std::clamp(sumEvaporite / columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter, 0.0,
                   maximumEvaporiteThicknessMeters);
    const double actualEvaporiteThickness = columns.evaporiteThicknessMeters[columnIndex];
    const bool evaporiteMatches = std::abs(expectedEvaporiteThickness - actualEvaporiteThickness) <=
                                  1.0e-9 * std::max({expectedEvaporiteThickness, actualEvaporiteThickness, 1.0});
    if (!matchesDerived(sumMafic, columns.basaltMassKilograms[columnIndex]) ||
        !matchesDerived(sumFelsic, columns.felsicMassKilograms[columnIndex]) ||
        !matchesDerived(sumCoarse, columns.coarseSiliciclasticMassKilograms[columnIndex]) ||
        !matchesDerived(sumFine, columns.fineSiliciclasticMassKilograms[columnIndex]) ||
        !matchesDerived(sumCarbonate, columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]) ||
        !evaporiteMatches || !matchesDerived(sumIron, columns.surfaceIronMassKilograms[columnIndex]) ||
        !matchesDerived(sumPoreFluid, columns.crustalPoreFluidMassKilograms[columnIndex])) {
        return false;
    }

    // Enforce invertible enthalpy-temperature-melt thermodynamic consistency (E <-> T, phi) on both mantle and crust.
    constexpr double thermodynamicRelativeTolerance = 1.0e-4;
    constexpr double thermodynamicAbsoluteTemperatureToleranceKelvin = 1.0e-6;
    constexpr double liquidFractionConsistencyTolerance = 1.0e-4;

    const auto expectedMantleThermalState = invertMantleSpecificEnthalpy(
        columns.mantleInternalEnergyJoules[columnIndex] / columns.mantleMassKilograms[columnIndex]);
    if (std::abs(columns.mantleTemperatureKelvin[columnIndex] - expectedMantleThermalState.temperatureKelvin) >
        thermodynamicRelativeTolerance * std::max(expectedMantleThermalState.temperatureKelvin, 1.0) +
            thermodynamicAbsoluteTemperatureToleranceKelvin) {
        return false;
    }

    const double totalCrustMassKilograms = columns.basaltMassKilograms[columnIndex] +
                                           columns.felsicMassKilograms[columnIndex] +
                                           columns.surfaceIronMassKilograms[columnIndex];
    if (totalCrustMassKilograms > 0.0) {
        const double felsicMassFraction =
            std::clamp(columns.felsicMassKilograms[columnIndex] / totalCrustMassKilograms, 0.0, 1.0);
        const double ironMassFraction =
            std::clamp(columns.surfaceIronMassKilograms[columnIndex] / totalCrustMassKilograms, 0.0, 1.0);
        const auto expectedCrustThermalState =
            invertCrustSpecificEnthalpy(columns.crustInternalEnergyJoules[columnIndex] / totalCrustMassKilograms,
                                        felsicMassFraction, ironMassFraction);
        if (std::abs(columns.crustTemperatureKelvin[columnIndex] - expectedCrustThermalState.temperatureKelvin) >
                thermodynamicRelativeTolerance * std::max(expectedCrustThermalState.temperatureKelvin, 1.0) +
                    thermodynamicAbsoluteTemperatureToleranceKelvin ||
            std::abs(columns.surfaceLiquidFraction[columnIndex] - expectedCrustThermalState.liquidFraction) >
                liquidFractionConsistencyTolerance) {
            return false;
        }
    } else if (columns.crustInternalEnergyJoules[columnIndex] > 0.0) {
        return false;
    }
    return true;
}

} // namespace derivean::simulation::planetColumns::detail
