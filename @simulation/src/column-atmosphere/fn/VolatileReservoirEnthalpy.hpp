#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"

#include <algorithm>

namespace derivean::simulation::columnAtmosphere {

// Exact target sensible internal energy [J] of mantle-dissolved volatile and subducted salt reservoirs at T_mantle.
[[nodiscard]] inline double computeMantleVolatileTargetEnergyJoules(const PlanetAtmosphereState& state,
                                                                    double meanMantleTemperatureKelvin) noexcept {
    const double clampedMantle = std::max(meanMantleTemperatureKelvin, 1.0);
    const double mantleWaterEnergy =
        state.mantleWaterMassKilograms * computeMantleDissolvedWaterSpecificEnthalpyJoulesPerKilogram(clampedMantle);
    const double mantleDryVolatileMass = state.mantleCarbonDioxideMassKilograms + state.mantleNitrogenMassKilograms;
    const double mantleDryVolatileEnergy =
        mantleDryVolatileMass * mantleDissolvedVolatileSpecificHeatJoulesPerKilogramKelvin * clampedMantle;
    const double mantleSaltEnergy =
        state.mantleSaltMassKilograms * evaporiteSaltSpecificHeatJoulesPerKilogramKelvin * clampedMantle;
    return mantleWaterEnergy + mantleDryVolatileEnergy + mantleSaltEnergy;
}

// Exact target sensible + latent internal energy [J] of surface-condensed, atmospheric, carbonate (CaCO3 = CO2 + CaO),
// evaporite salt, and dissolved pore-solute reservoirs at T_surf, subtracting Ice Ih fusion latent heat (Feistel &
// Wagner 2006: L_f = 333.55 kJ/kg) for frozen surface ice so sublimation obeys Hess's law (L_s = L_v + L_f).
[[nodiscard]] inline double computeSurfaceVolatileTargetEnergyJoules(
    const PlanetAtmosphereState& state, double meanSurfaceTemperatureKelvin,
    double spatialSurfaceWaterMassKilograms = 0.0, double spatialSurfaceIceMassKilograms = 0.0,
    double spatialVegetationCarbonMassKilograms = 0.0, double spatialCrustalPoreFluidMassKilograms = 0.0,
    double spatialEvaporiteMassKilograms = 0.0, double spatialPoreCarbonateSoluteMassKilograms = 0.0,
    double spatialPoreSilicaSoluteMassKilograms = 0.0, double spatialPoreHaliteSoluteMassKilograms = 0.0) noexcept {
    const double clampedSurface = std::max(meanSurfaceTemperatureKelvin, 1.0);
    const double totalCarbonateRockAndSoluteMass =
        state.crustCarbonateCarbonDioxideMassKilograms * stoichiometricCarbonateMassPerCarbonDioxideMass +
        std::max(0.0, state.dissolvedSurfaceCarbonateMassKilograms) +
        std::max(0.0, spatialPoreCarbonateSoluteMassKilograms);
    const double carbonateEnergy =
        totalCarbonateRockAndSoluteMass * crustalCarbonateSpecificHeatJoulesPerKilogramKelvin * clampedSurface;
    const double totalSurfaceAndCrustSaltMass = std::max(0.0, state.dissolvedSurfaceSaltMassKilograms) +
                                                std::max(0.0, spatialEvaporiteMassKilograms) +
                                                std::max(0.0, spatialPoreHaliteSoluteMassKilograms);
    const double saltEnergy =
        totalSurfaceAndCrustSaltMass * evaporiteSaltSpecificHeatJoulesPerKilogramKelvin * clampedSurface;
    const double totalDissolvedSilicaMass =
        std::max(0.0, state.dissolvedSurfaceSilicaMassKilograms) + std::max(0.0, spatialPoreSilicaSoluteMassKilograms);
    const double silicaSoluteEnergy =
        totalDissolvedSilicaMass * dissolvedSilicaSpecificHeatJoulesPerKilogramKelvin * clampedSurface;
    const double freeCondensedSurfaceWaterMass =
        std::max(0.0, state.condensedSurfaceWaterMassKilograms) + std::max(0.0, spatialSurfaceWaterMassKilograms);
    const double totalCondensedSurfaceWaterMass =
        freeCondensedSurfaceWaterMass + std::max(0.0, spatialCrustalPoreFluidMassKilograms);
    const double liquidWaterEnergy =
        totalCondensedSurfaceWaterMass * computeCondensedWaterSpecificEnthalpyJoulesPerKilogram(clampedSurface);
    const double clampedIceMass = std::clamp(spatialSurfaceIceMassKilograms, 0.0, freeCondensedSurfaceWaterMass);
    const double fusionEnthalpyOffset =
        std::min(clampedIceMass * waterLatentHeatOfFusionJoulesPerKilogram, liquidWaterEnergy);
    const double condensedWaterEnergy = liquidWaterEnergy - fusionEnthalpyOffset;
    const double waterVaporEnergy =
        state.atmosphericWaterVaporMassKilograms * computeWaterVaporSpecificEnthalpyJoulesPerKilogram(clampedSurface);
    const double carbonDioxideEnergy = state.atmosphericCarbonDioxideMassKilograms *
                                       carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin * clampedSurface;
    const double nitrogenEnergy =
        state.atmosphericNitrogenMassKilograms * nitrogenGasSpecificHeatJoulesPerKilogramKelvin * clampedSurface;
    const double oxygenEnergy =
        state.atmosphericOxygenMassKilograms * oxygenGasSpecificHeatJoulesPerKilogramKelvin * clampedSurface;
    const double crustalOxidizedOxygenEnergy = state.crustalOxidizedOxygenMassKilograms *
                                               crustalOxidizedOxygenSpecificHeatJoulesPerKilogramKelvin *
                                               clampedSurface;
    const double organicCarbonEnergy =
        (state.buriedOrganicCarbonMassKilograms + std::max(0.0, spatialVegetationCarbonMassKilograms)) *
        organicCarbonSpecificHeatJoulesPerKilogramKelvin * clampedSurface;
    const double silicateVaporEnergy = state.atmosphericSilicateVaporMassKilograms *
                                       computeSilicateVaporSpecificEnthalpyJoulesPerKilogram(clampedSurface);
    return carbonateEnergy + saltEnergy + silicaSoluteEnergy + condensedWaterEnergy + waterVaporEnergy +
           carbonDioxideEnergy + nitrogenEnergy + oxygenEnergy + crustalOxidizedOxygenEnergy + organicCarbonEnergy +
           silicateVaporEnergy;
}

// Target sensible + latent internal energy [J] of all volatile, salt, atmosphere, and organic reservoirs at
// (T_surf, T_m).
[[nodiscard]] inline double computeVolatileReservoirTargetEnergyJoules(
    const PlanetAtmosphereState& state, double meanSurfaceTemperatureKelvin, double meanMantleTemperatureKelvin,
    double spatialSurfaceWaterMassKilograms = 0.0, double spatialSurfaceIceMassKilograms = 0.0,
    double spatialVegetationCarbonMassKilograms = 0.0, double spatialCrustalPoreFluidMassKilograms = 0.0,
    double spatialEvaporiteMassKilograms = 0.0, double spatialPoreCarbonateSoluteMassKilograms = 0.0,
    double spatialPoreSilicaSoluteMassKilograms = 0.0, double spatialPoreHaliteSoluteMassKilograms = 0.0) noexcept {
    return computeMantleVolatileTargetEnergyJoules(state, meanMantleTemperatureKelvin) +
           computeSurfaceVolatileTargetEnergyJoules(
               state, meanSurfaceTemperatureKelvin, spatialSurfaceWaterMassKilograms, spatialSurfaceIceMassKilograms,
               spatialVegetationCarbonMassKilograms, spatialCrustalPoreFluidMassKilograms,
               spatialEvaporiteMassKilograms, spatialPoreCarbonateSoluteMassKilograms,
               spatialPoreSilicaSoluteMassKilograms, spatialPoreHaliteSoluteMassKilograms);
}

} // namespace derivean::simulation::columnAtmosphere
