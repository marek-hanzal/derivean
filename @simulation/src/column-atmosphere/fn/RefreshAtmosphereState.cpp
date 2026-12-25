#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-biosphere/fn/EvaluateChapmanOzoneColumn.hpp"
#include "material/constant/ThermodynamicConstants.hpp"

#include <algorithm>

namespace derivean::simulation::columnAtmosphere {

void refreshHydrostaticAtmosphereState(PlanetAtmosphereState& state, double surfaceGravityMetersPerSecondSquared,
                                       double surfaceAreaSquareMeters, double meanSurfaceTemperatureKelvin) noexcept {
    const double gravity = std::max(surfaceGravityMetersPerSecondSquared, 0.1);
    const double area = std::max(surfaceAreaSquareMeters, 1.0);
    const double temperature = std::max(meanSurfaceTemperatureKelvin, 10.0);
    const double pressurePerKilogram = gravity / area;

    const double waterMass = std::max(0.0, state.atmosphericWaterVaporMassKilograms);
    const double carbonDioxideMass = std::max(0.0, state.atmosphericCarbonDioxideMassKilograms);
    const double nitrogenMass = std::max(0.0, state.atmosphericNitrogenMassKilograms);
    const double oxygenMass = std::max(0.0, state.atmosphericOxygenMassKilograms);
    const double silicateMass = std::max(0.0, state.atmosphericSilicateVaporMassKilograms);
    const double totalMass = waterMass + carbonDioxideMass + nitrogenMass + oxygenMass + silicateMass;

    if (totalMass > 0.0) {
        const double waterMoles = waterMass / waterMolarMassKilogramsPerMole;
        const double carbonDioxideMoles = carbonDioxideMass / carbonDioxideMolarMassKilogramsPerMole;
        const double nitrogenMoles = nitrogenMass / nitrogenMolarMassKilogramsPerMole;
        const double oxygenMoles = oxygenMass / oxygenMolarMassKilogramsPerMole;
        const double silicateMoles = silicateMass / silicateVaporMolarMassKilogramsPerMole;
        const double totalMoles = waterMoles + carbonDioxideMoles + nitrogenMoles + oxygenMoles + silicateMoles;

        state.surfacePressurePascals = totalMass * pressurePerKilogram;
        if (totalMoles > 0.0) {
            state.waterVaporPartialPressurePascals = (waterMoles / totalMoles) * state.surfacePressurePascals;
            state.carbonDioxidePartialPressurePascals =
                (carbonDioxideMoles / totalMoles) * state.surfacePressurePascals;
            state.nitrogenPartialPressurePascals = (nitrogenMoles / totalMoles) * state.surfacePressurePascals;
            state.oxygenPartialPressurePascals = (oxygenMoles / totalMoles) * state.surfacePressurePascals;
            state.silicateVaporPartialPressurePascals = (silicateMoles / totalMoles) * state.surfacePressurePascals;
            state.ozoneColumnDobsonUnits =
                columnBiosphere::evaluateChapmanOzoneColumnDobsonUnits(state.oxygenPartialPressurePascals);
            state.meanMolarMassKilogramsPerMole = std::clamp(totalMass / totalMoles, 0.002, 0.10);
        } else {
            state.waterVaporPartialPressurePascals = 0.0;
            state.carbonDioxidePartialPressurePascals = 0.0;
            state.nitrogenPartialPressurePascals = 0.0;
            state.oxygenPartialPressurePascals = 0.0;
            state.silicateVaporPartialPressurePascals = 0.0;
            state.ozoneColumnDobsonUnits = 0.0;
            state.meanMolarMassKilogramsPerMole = earthReferenceAirMolarMassKilogramsPerMole;
        }
        state.scaleHeightMeters = std::clamp((material::universalGasConstantJoulesPerMoleKelvin * temperature) /
                                                 (state.meanMolarMassKilogramsPerMole * gravity),
                                             1000.0, 250'000.0);
    } else {
        state.surfacePressurePascals = 0.0;
        state.waterVaporPartialPressurePascals = 0.0;
        state.carbonDioxidePartialPressurePascals = 0.0;
        state.nitrogenPartialPressurePascals = 0.0;
        state.oxygenPartialPressurePascals = 0.0;
        state.silicateVaporPartialPressurePascals = 0.0;
        state.ozoneColumnDobsonUnits = 0.0;
        state.meanMolarMassKilogramsPerMole = earthReferenceAirMolarMassKilogramsPerMole;
        state.scaleHeightMeters = 8400.0;
    }
}

void refreshRadiativeAtmosphereState(PlanetAtmosphereState& state, double surfaceGravityMetersPerSecondSquared,
                                     double meanSurfaceTemperatureKelvin, double bareSurfaceBondAlbedo,
                                     double spatialSurfaceWaterMassKilograms) noexcept {
    const double gravity = std::max(surfaceGravityMetersPerSecondSquared, 0.1);
    const double temperature = std::max(meanSurfaceTemperatureKelvin, 10.0);
    const auto radiative = evaluateAtmosphericRadiativeProperties(state, gravity, temperature, bareSurfaceBondAlbedo,
                                                                  spatialSurfaceWaterMassKilograms);
    state.infraredOpticalDepth = radiative.infraredOpticalDepth;
    state.greenhouseBlanketingFactor = radiative.greenhouseBlanketingFactor;
    state.effectiveBondAlbedo = radiative.effectiveBondAlbedo;
    state.steamSaturationFraction = radiative.steamSaturationFraction;
    state.silicateCondensateFraction = radiative.silicateCondensateFraction;
}

void refreshDerivedAtmosphereState(PlanetAtmosphereState& state, double surfaceGravityMetersPerSecondSquared,
                                   double surfaceAreaSquareMeters, double meanSurfaceTemperatureKelvin,
                                   double bareSurfaceBondAlbedo, double spatialSurfaceWaterMassKilograms) noexcept {
    refreshHydrostaticAtmosphereState(state, surfaceGravityMetersPerSecondSquared, surfaceAreaSquareMeters,
                                      meanSurfaceTemperatureKelvin);
    refreshRadiativeAtmosphereState(state, surfaceGravityMetersPerSecondSquared, meanSurfaceTemperatureKelvin,
                                    bareSurfaceBondAlbedo, spatialSurfaceWaterMassKilograms);
}

} // namespace derivean::simulation::columnAtmosphere
