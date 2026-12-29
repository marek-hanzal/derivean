#pragma once

namespace derivean::simulation::atmosphereState {

// Authoritative global conserved volatile, atmospheric gas, crustal carbonate, condensed surface water, and escape
// state carried by PlanetColumns. All reservoirs conserve constituent mass and internal energy atomically per step.
struct PlanetAtmosphereState {
    // --- Conserved Interior & Surface-Condensed Volatile & Dissolved Salt/Solute Reservoirs [kg] ---
    double mantleWaterMassKilograms = 0.0;
    double mantleCarbonDioxideMassKilograms = 0.0;
    double mantleNitrogenMassKilograms = 0.0;
    double mantleSaltMassKilograms = 0.0;
    double crustCarbonateCarbonDioxideMassKilograms = 0.0;
    double condensedSurfaceWaterMassKilograms = 0.0;
    double dissolvedSurfaceSaltMassKilograms = 0.0;
    double dissolvedSurfaceCarbonateMassKilograms = 0.0;
    double dissolvedSurfaceSilicaMassKilograms = 0.0;

    // --- Conserved Atmospheric Gas Constituents [kg] ---
    double atmosphericWaterVaporMassKilograms = 0.0;
    double atmosphericCarbonDioxideMassKilograms = 0.0;
    double atmosphericNitrogenMassKilograms = 0.0;
    double atmosphericOxygenMassKilograms = 0.0;
    double atmosphericSilicateVaporMassKilograms = 0.0;

    // --- Conserved Crustal Biogeochemical Redox Reservoirs [kg] ---
    double buriedOrganicCarbonMassKilograms = 0.0;
    double crustalOxidizedOxygenMassKilograms = 0.0;

    // --- Conserved Volatile + Atmospheric Sensible & Latent Internal Energy [J] ---
    double volatileAndAtmosphereInternalEnergyJoules = 0.0;

    // --- Monotonic Cumulative Space-Escape Conservation Ledgers [kg, J] ---
    double cumulativeEscapedWaterMassKilograms = 0.0;
    double cumulativeEscapedCarbonDioxideMassKilograms = 0.0;
    double cumulativeEscapedNitrogenMassKilograms = 0.0;
    double cumulativeEscapedOxygenMassKilograms = 0.0;
    double cumulativeEscapedSilicateVaporMassKilograms = 0.0;
    double cumulativeEscapedAtmosphericEnergyJoules = 0.0;

    // --- Monotonic Cumulative Bolide Volatile Delivery Conservation Ledgers [kg] ---
    double cumulativeBolideDeliveredWaterMassKilograms = 0.0;
    double cumulativeBolideDeliveredCarbonDioxideMassKilograms = 0.0;
    double cumulativeBolideDeliveredNitrogenMassKilograms = 0.0;

    // --- Derived Hydrostatic, Radiative, and Optical State (recomputed from authoritative masses & temperature) ---
    double surfacePressurePascals = 0.0;
    double waterVaporPartialPressurePascals = 0.0;
    double carbonDioxidePartialPressurePascals = 0.0;
    double nitrogenPartialPressurePascals = 0.0;
    double oxygenPartialPressurePascals = 0.0;
    double silicateVaporPartialPressurePascals = 0.0;
    double ozoneColumnDobsonUnits = 0.0;
    double meanMolarMassKilogramsPerMole = 0.0289647;
    double scaleHeightMeters = 8400.0;
    double infraredOpticalDepth = 0.0;
    double greenhouseBlanketingFactor = 1.0;
    double effectiveBondAlbedo = 0.08;
    double steamSaturationFraction = 0.0;
    double silicateCondensateFraction = 0.0;
    // Reference initial magma-ocean melt fraction recorded at t = 0 so crystallization exsolution tracks actual
    // solidification monotonically without fabricating volatiles.
    double minimumObservedMagmaOceanFraction = 0.0;
    // Last committed mean mantle temperature [K] equilibrated with mantle-dissolved volatiles so sensible enthalpy
    // changes of mantle-dissolved volatiles route exclusively to mantle columns rather than leaking into surface crust.
    double lastEquilibratedMantleTemperatureKelvin = 0.0;

    [[nodiscard]] double totalAtmosphericGasMassKilograms() const noexcept {
        return atmosphericWaterVaporMassKilograms + atmosphericCarbonDioxideMassKilograms +
               atmosphericNitrogenMassKilograms + atmosphericOxygenMassKilograms +
               atmosphericSilicateVaporMassKilograms;
    }

    [[nodiscard]] double totalPlanetaryVolatileMassKilograms() const noexcept {
        return mantleWaterMassKilograms + mantleCarbonDioxideMassKilograms + mantleNitrogenMassKilograms +
               mantleSaltMassKilograms + crustCarbonateCarbonDioxideMassKilograms + condensedSurfaceWaterMassKilograms +
               dissolvedSurfaceSaltMassKilograms + dissolvedSurfaceCarbonateMassKilograms +
               dissolvedSurfaceSilicaMassKilograms + buriedOrganicCarbonMassKilograms +
               crustalOxidizedOxygenMassKilograms + atmosphericWaterVaporMassKilograms +
               atmosphericCarbonDioxideMassKilograms + atmosphericNitrogenMassKilograms +
               atmosphericOxygenMassKilograms;
    }

    bool operator==(const PlanetAtmosphereState&) const = default;
};

} // namespace derivean::simulation::atmosphereState
