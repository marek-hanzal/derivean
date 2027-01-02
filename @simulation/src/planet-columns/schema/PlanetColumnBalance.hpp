#pragma once

#include "planet-columns/schema/BolideConservationLedger.hpp"

namespace derivean::simulation::planetColumns {

// Exact Neumaier-summed conserved mass, energy, and momentum ledger across the entire planet.
struct PlanetColumnBalance {
    double coreMassKilograms = 0.0;
    double surfaceIronMassKilograms = 0.0;
    double mantleMassKilograms = 0.0;
    double basaltMassKilograms = 0.0;
    double felsicMassKilograms = 0.0;
    double crustalPoreFluidMassKilograms = 0.0;
    double spatialEvaporiteMassKilograms = 0.0;
    double dissolvedSurfaceSaltMassKilograms = 0.0;
    double mantleSaltMassKilograms = 0.0;
    double crustalPoreCarbonateSoluteMassKilograms = 0.0;
    double crustalPoreSilicaAndIronSoluteMassKilograms = 0.0;
    double crustalPoreHaliteSoluteMassKilograms = 0.0;
    double dissolvedSurfaceCarbonateMassKilograms = 0.0;
    double dissolvedSurfaceSilicaMassKilograms = 0.0;
    double boundCarbonateCationMassKilograms = 0.0;
    double waterMassKilograms = 0.0;
    double surfaceIceMassKilograms = 0.0;
    double continentalIceMassKilograms = 0.0;
    double seaIceAreaFraction = 0.0;
    double atmosphereGasMassKilograms = 0.0;
    double atmosphericOxygenMassKilograms = 0.0;
    double atmosphericSilicateVaporMassKilograms = 0.0;
    double mantleVolatileMassKilograms = 0.0;
    double crustCarbonateMassKilograms = 0.0;
    double spatialCrustCarbonateMassKilograms = 0.0;
    double spatialVegetationCarbonMassKilograms = 0.0;
    double buriedOrganicCarbonMassKilograms = 0.0;
    double crustalOxidizedOxygenMassKilograms = 0.0;
    double condensedSurfaceWaterMassKilograms = 0.0;
    double totalConservedWaterMassKilograms = 0.0;
    double totalConservedCarbonDioxideMassKilograms = 0.0;
    double totalConservedElementalCarbonMassKilograms = 0.0;
    double totalConservedRedoxOxygenMassKilograms = 0.0;
    double totalConservedNitrogenMassKilograms = 0.0;
    double totalConservedEvaporiteSaltMassKilograms = 0.0;
    double cumulativeEscapedWaterMassKilograms = 0.0;
    double cumulativeEscapedCarbonDioxideMassKilograms = 0.0;
    double cumulativeEscapedNitrogenMassKilograms = 0.0;
    double cumulativeEscapedOxygenMassKilograms = 0.0;
    double cumulativeEscapedSilicateVaporMassKilograms = 0.0;
    double cumulativeBolideDeliveredWaterMassKilograms = 0.0;
    double cumulativeBolideDeliveredCarbonDioxideMassKilograms = 0.0;
    double cumulativeBolideDeliveredNitrogenMassKilograms = 0.0;
    double totalMassKilograms = 0.0;

    double coreInternalEnergyJoules = 0.0;
    double coreInternalEnergyCompensationJoules = 0.0;
    double mantleInternalEnergyJoules = 0.0;
    double mantleInternalEnergyCompensationJoules = 0.0;
    double crustInternalEnergyJoules = 0.0;
    double crustInternalEnergyCompensationJoules = 0.0;
    double volatileAndAtmosphereInternalEnergyJoules = 0.0;
    double cumulativeEscapedAtmosphericEnergyJoules = 0.0;
    double totalInternalEnergyJoules = 0.0;
    double lithosphericGravitationalPotentialEnergyJoules = 0.0;
    double lithosphericGravitationalPotentialEnergyCompensationJoules = 0.0;
    double lithosphericKineticEnergyJoules = 0.0;
    double mantleKineticEnergyJoules = 0.0;
    double totalMechanicalEnergyJoules = 0.0;
    double totalEnergyJoules = 0.0;

    double cumulativeRadiatedEnergyJoules = 0.0;
    double cumulativeRadiatedEnergyCompensationJoules = 0.0;
    double cumulativeSolarInputEnergyJoules = 0.0;
    double cumulativeSolarInputEnergyCompensationJoules = 0.0;
    double cumulativeRadiogenicHeatJoules = 0.0;
    double cumulativeRadiogenicHeatCompensationJoules = 0.0;
    double cumulativeMechanicalToInternalWorkJoules = 0.0;
    double cumulativeMechanicalToInternalWorkCompensationJoules = 0.0;
    double cumulativeViscousMechanicalDissipationJoules = 0.0;
    double cumulativeViscousMechanicalDissipationCompensationJoules = 0.0;
    double cumulativeBuoyancyMechanicalWorkJoules = 0.0;
    double cumulativeBuoyancyMechanicalWorkCompensationJoules = 0.0;
    double cumulativeSegregatedCoreIronMassKilograms = 0.0;
    double cumulativeSegregatedCoreIronMassCompensationKilograms = 0.0;
    BolideConservationLedger bolideLedger{};

    double surfaceAtmosphericPressurePascals = 0.0;
    double totalAbsoluteBasalHeatPowerWatts = 0.0;
    double totalNetSurfaceHeatPowerWatts = 0.0;
    double maximumCrustAgeSeconds = 0.0;
    double minimumSurfaceTemperatureKelvin = 0.0;
    double meanSurfaceTemperatureKelvin = 0.0;
    double maximumSurfaceTemperatureKelvin = 0.0;
    double meanMantleTemperatureKelvin = 0.0;
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
};

} // namespace derivean::simulation::planetColumns
