#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/VolatileReservoirEnthalpy.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "sandbox-planet/schema/SandboxColumnTemplate.hpp"

#include <algorithm>
#include <cstddef>
#include <numbers>

namespace derivean::engine::sandboxPlanet::detail {

struct SandboxChunkAccumulators {
    double solidAngle = 0.0;
    double weightedSurfaceTemperature = 0.0;
    double weightedMantleTemperature = 0.0;
    double spatialWaterMass = 0.0;
    double spatialIceMass = 0.0;
    double spatialCarbonateCarbonDioxideMass = 0.0;
    double spatialVegetationCarbonMass = 0.0;
    double spatialPoreFluidMass = 0.0;
    double spatialEvaporiteMass = 0.0;
};

inline void writeColumnStratigraphyFromTemplate(simulation::planetColumns::PlanetColumns& columns,
                                                std::size_t columnIndex,
                                                const SandboxColumnTemplate& columnTemplate) noexcept {
    using namespace simulation::columnStratigraphy;
    using namespace simulation::planetColumns;

    const double totalBasaltPerArea =
        std::max(0.0, columnTemplate.basaltThicknessMeters) * referenceBasaltDensityKilogramsPerCubicMeter;
    const double totalFelsicPerArea =
        std::max(0.0, columnTemplate.felsicThicknessMeters) * referenceFelsicDensityKilogramsPerCubicMeter;
    const double coarsePerArea = std::max(0.0, columnTemplate.coarseSiliciclasticThicknessMeters) *
                                 coarseSiliciclasticDensityKilogramsPerCubicMeter;
    const double finePerArea =
        std::max(0.0, columnTemplate.fineSiliciclasticThicknessMeters) * fineSiliciclasticDensityKilogramsPerCubicMeter;
    const double carbonateCarbonDioxidePerArea =
        (std::max(0.0, columnTemplate.carbonateThicknessMeters) * carbonateRockDensityKilogramsPerCubicMeter) /
        simulation::planetColumns::stoichiometricCarbonateMassPerCarbonDioxideMass;
    const double evaporitePerArea =
        std::max(0.0, columnTemplate.evaporiteThicknessMeters) * evaporiteGrainDensityKilogramsPerCubicMeter;
    const double poreFluidPerArea = std::max(0.0, columnTemplate.poreFluidMassPerSquareMeter);

    const bool hasSurficialCover = (coarsePerArea > 0.0) || (finePerArea > 0.0) ||
                                   (carbonateCarbonDioxidePerArea > 0.0) || (evaporitePerArea > 0.0) ||
                                   (poreFluidPerArea > 0.0);

    const double totalSilicatePerArea = totalBasaltPerArea + totalFelsicPerArea;
    const double clampedClasticTotal = std::min(coarsePerArea + finePerArea, totalSilicatePerArea * 0.5);
    const double felsicShare = totalSilicatePerArea > 0.0 ? (totalFelsicPerArea / totalSilicatePerArea) : 0.0;
    const double coverFelsicPerArea =
        hasSurficialCover ? std::min(totalFelsicPerArea, clampedClasticTotal * felsicShare) : 0.0;
    const double coverMaficPerArea =
        hasSurficialCover ? std::min(totalBasaltPerArea, std::max(0.0, clampedClasticTotal - coverFelsicPerArea)) : 0.0;

    StratigraphicHorizonUnit basementUnit{};
    basementUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, totalBasaltPerArea - coverMaficPerArea);
    basementUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, totalFelsicPerArea - coverFelsicPerArea);
    basementUnit.porosityFraction = intrusiveCrystallineInitialPorosityFraction;
    basementUnit.cementationFraction = 1.0F;
    basementUnit.brittleDamageFraction = static_cast<float>(std::clamp(columnTemplate.brittleDamage, 0.0, 0.999));
    basementUnit.fabricStrikeRadians = static_cast<float>(columnTemplate.lithosphereFabric * std::numbers::pi);
    basementUnit.depositionTimeGigayears = 1.5F;
    writeStratigraphicHorizonUnit(columns.stratigraphy, columnIndex, 0U, basementUnit);

    if (hasSurficialCover) {
        const double actualCoverSilicate = coverMaficPerArea + coverFelsicPerArea;
        const double clasticScale =
            (coarsePerArea + finePerArea) > actualCoverSilicate && (coarsePerArea + finePerArea) > 0.0
                ? (actualCoverSilicate / (coarsePerArea + finePerArea))
                : 1.0;
        const float cementation =
            static_cast<float>(std::clamp(columnTemplate.sedimentLithificationFraction, 0.0, 1.0));
        StratigraphicHorizonUnit coverUnit{};
        coverUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter = coverMaficPerArea;
        coverUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter = coverFelsicPerArea;
        coverUnit.coarseClasticMassPerAreaKilogramsPerSquareMeter = coarsePerArea * clasticScale;
        coverUnit.fineClasticMassPerAreaKilogramsPerSquareMeter = finePerArea * clasticScale;
        coverUnit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = carbonateCarbonDioxidePerArea;
        coverUnit.evaporiteMassPerAreaKilogramsPerSquareMeter = evaporitePerArea;
        coverUnit.poreFluidMassPerAreaKilogramsPerSquareMeter = poreFluidPerArea;
        coverUnit.porosityFraction = std::clamp(0.04F + 0.18F * (1.0F - cementation), 0.0F, 0.45F);
        coverUnit.cementationFraction = cementation;
        coverUnit.brittleDamageFraction = static_cast<float>(std::clamp(columnTemplate.brittleDamage, 0.0, 0.999));
        coverUnit.fabricStrikeRadians = static_cast<float>(columnTemplate.lithosphereFabric * std::numbers::pi);
        coverUnit.depositionTimeGigayears = 4.2F;
        writeStratigraphicHorizonUnit(columns.stratigraphy, columnIndex, 1U, coverUnit);
        columns.stratigraphy.activeUnitCount[columnIndex] = 2U;
    } else {
        clearStratigraphicHorizonSlot(columns.stratigraphy, columnIndex, 1U);
        columns.stratigraphy.activeUnitCount[columnIndex] = 1U;
    }
}

inline void populateSandboxAtmosphere(simulation::planetColumns::PlanetColumns& columns,
                                      const SandboxChunkAccumulators& totals) noexcept {
    using namespace simulation::atmosphereState;
    using namespace simulation::columnAtmosphere;

    const double meanSurfaceTemperatureKelvin =
        totals.solidAngle > 0.0 ? (totals.weightedSurfaceTemperature / totals.solidAngle) : 289.0;
    const double meanMantleTemperatureKelvin =
        totals.solidAngle > 0.0 ? (totals.weightedMantleTemperature / totals.solidAngle) : 1'620.0;
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double radius = std::max(columns.parameters.referenceRadiusMeters, 1.0);
    const double sphereSurfaceAreaSquareMeters = 4.0 * std::numbers::pi * radius * radius;

    PlanetAtmosphereState atmosphere{};
    if (columns.parameters.enableAtmosphere) {
        // Earth-like 1-bar O2/N2 atmosphere (~78.1 kPa N2, ~21.2 kPa O2, ~40 Pa CO2, ~1.0 kPa H2O vapor).
        constexpr double nitrogenPartialPressurePascals = 78'080.0;
        constexpr double oxygenPartialPressurePascals = earthReferenceOxygenPartialPressurePascals;
        constexpr double carbonDioxidePartialPressurePascals = 40.0;
        constexpr double waterVaporPartialPressurePascals = 1'000.0;
        const double totalTargetPressurePascals = nitrogenPartialPressurePascals + oxygenPartialPressurePascals +
                                                  carbonDioxidePartialPressurePascals +
                                                  waterVaporPartialPressurePascals;
        const double molarWeightedPressure =
            nitrogenPartialPressurePascals * nitrogenMolarMassKilogramsPerMole +
            oxygenPartialPressurePascals * oxygenMolarMassKilogramsPerMole +
            carbonDioxidePartialPressurePascals * carbonDioxideMolarMassKilogramsPerMole +
            waterVaporPartialPressurePascals * waterMolarMassKilogramsPerMole;
        const double totalMolesPerArea =
            (totalTargetPressurePascals / gravity) / (molarWeightedPressure / totalTargetPressurePascals);
        const auto gasMassForPartialPressure = [&](double partialPressurePascals, double molarMass) noexcept {
            const double moleFraction = partialPressurePascals / totalTargetPressurePascals;
            return moleFraction * totalMolesPerArea * molarMass * sphereSurfaceAreaSquareMeters;
        };
        atmosphere.atmosphericNitrogenMassKilograms =
            gasMassForPartialPressure(nitrogenPartialPressurePascals, nitrogenMolarMassKilogramsPerMole);
        atmosphere.atmosphericOxygenMassKilograms =
            gasMassForPartialPressure(oxygenPartialPressurePascals, oxygenMolarMassKilogramsPerMole);
        atmosphere.atmosphericCarbonDioxideMassKilograms =
            gasMassForPartialPressure(carbonDioxidePartialPressurePascals, carbonDioxideMolarMassKilogramsPerMole);
        atmosphere.atmosphericWaterVaporMassKilograms =
            gasMassForPartialPressure(waterVaporPartialPressurePascals, waterMolarMassKilogramsPerMole);
    }

    atmosphere.crustCarbonateCarbonDioxideMassKilograms = totals.spatialCarbonateCarbonDioxideMass;
    atmosphere.dissolvedSurfaceSaltMassKilograms = totals.spatialWaterMass * earthReferenceSeawaterSalinityMassFraction;
    atmosphere.mantleWaterMassKilograms = 8.0e20;
    atmosphere.mantleCarbonDioxideMassKilograms = 1.1e20;
    atmosphere.mantleNitrogenMassKilograms = 1.0e18;
    atmosphere.mantleSaltMassKilograms = 1.8e19;
    atmosphere.minimumObservedMagmaOceanFraction = 0.0;
    atmosphere.lastEquilibratedMantleTemperatureKelvin = meanMantleTemperatureKelvin;

    refreshDerivedAtmosphereState(atmosphere, gravity, sphereSurfaceAreaSquareMeters, meanSurfaceTemperatureKelvin,
                                  0.09, totals.spatialWaterMass);
    atmosphere.volatileAndAtmosphereInternalEnergyJoules = computeVolatileReservoirTargetEnergyJoules(
        atmosphere, meanSurfaceTemperatureKelvin, meanMantleTemperatureKelvin, totals.spatialWaterMass,
        totals.spatialIceMass, totals.spatialVegetationCarbonMass, totals.spatialPoreFluidMass,
        totals.spatialEvaporiteMass);
    columns.atmosphere = atmosphere;
}

} // namespace derivean::engine::sandboxPlanet::detail
