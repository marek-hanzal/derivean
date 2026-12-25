#pragma once

namespace derivean::simulation::columnAtmosphere::detail {

struct AtmosphericRadiativeColumnState {
    double effectiveSurfaceAreaSquareMeters = 0.0;
    double pressurePerKilogram = 0.0;
    double carbonDioxideMassKilograms = 0.0;
    double nitrogenMassKilograms = 0.0;
    double oxygenMassKilograms = 0.0;
    double effectiveWaterVaporMassKilograms = 0.0;
    double silicateVaporMassKilograms = 0.0;
    double dryHydrostaticPressurePascals = 0.0;
    double effectiveTotalMassKilograms = 0.0;
    double effectiveTotalPressurePascals = 0.0;
    double meanMolarMassKilogramsPerMole = 0.0;
    double carbonDioxideMoleFraction = 0.0;
    double nitrogenMoleFraction = 0.0;
    double oxygenMoleFraction = 0.0;
    double waterVaporMoleFraction = 0.0;
    double silicateVaporMoleFraction = 0.0;
    double waterVaporPartialPressurePascals = 0.0;
    double silicateVaporPartialPressurePascals = 0.0;
    double waterSaturationPressurePascals = 0.0;
    double silicateSaturationPressurePascals = 0.0;
};

struct InfraredGreenhouseEvaluation {
    double totalOpticalDepth = 0.0;
    double greenhouseBlanketingFactor = 1.0;
};

[[nodiscard]] InfraredGreenhouseEvaluation evaluateInfraredGreenhouseBlanketing(
    const AtmosphericRadiativeColumnState& columnState, double surfaceGravityMetersPerSecondSquared,
    double temperatureKelvin) noexcept;

} // namespace derivean::simulation::columnAtmosphere::detail
