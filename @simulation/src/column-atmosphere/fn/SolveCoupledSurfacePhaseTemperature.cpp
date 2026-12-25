#include "column-atmosphere/fn/EvolveColumnAtmosphereInternal.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/EquilibrateAtmosphericVaporPhases.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnAtmosphere::detail {

double computeTargetVolatileWithPendingCarbonDioxideJoules(
    const PlanetAtmosphereState& atmosphere, double surfaceTemperatureKelvin, double mantleTemperatureKelvin,
    double spatialWaterMassKilograms, double spatialIceMassKilograms, double pendingCarbonDioxideKilograms,
    double spatialVegetationCarbonMassKilograms) noexcept {
    return computeVolatileReservoirTargetEnergyJoules(atmosphere, surfaceTemperatureKelvin, mantleTemperatureKelvin,
                                                      spatialWaterMassKilograms, spatialIceMassKilograms,
                                                      spatialVegetationCarbonMassKilograms) +
           std::max(0.0, pendingCarbonDioxideKilograms) * carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin *
               surfaceTemperatureKelvin;
}

double solveCoupledSurfacePhaseEquilibriumTemperatureKelvin(const PlanetAtmosphereState& atmosphere,
                                                            const GlobalColumnSurfaceSummary& surface,
                                                            double gravityMetersPerSecondSquared,
                                                            double pendingAtmosphericCarbonDioxideKilograms) noexcept {
    const double initialSurfaceTemperature = std::clamp(surface.meanSurfaceTemperatureKelvin, 10.0, 6000.0);
    const double crustHeatCapacity = surface.totalCrustHeatCapacityJoulesPerKelvin;
    if (!(crustHeatCapacity > 0.0)) {
        return initialSurfaceTemperature;
    }

    const double surfaceArea = surface.totalSurfaceAreaSquareMeters;
    const double meanMantleTemperature = std::max(surface.meanMantleTemperatureKelvin, 10.0);
    const double referenceCrustSpecificEnthalpy = planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
        std::max(surface.meanCrustTemperatureKelvin, 10.0), 0.0, 0.0);
    const double clampedPendingCarbonDioxide = std::max(0.0, pendingAtmosphericCarbonDioxideKilograms);
    const double storedVolatileEnergy = atmosphere.volatileAndAtmosphereInternalEnergyJoules;

    const auto evaluateCoupledEnergyResidualJoules = [&](double candidateTemperatureKelvin) noexcept {
        const double clampedCandidate = std::clamp(candidateTemperatureKelvin, 10.0, 6000.0);
        PlanetAtmosphereState trialAtmosphere = atmosphere;
        const double signedBasaltMassDeltaKilograms = equilibrateTrialAtmosphereVaporPhases(
            trialAtmosphere, surface.totalBasaltMassKilograms, clampedCandidate, surfaceArea,
            gravityMetersPerSecondSquared, surface.totalSpatialSurfaceWaterMassKilograms);

        const double trialIceMass =
            std::min(surface.totalSpatialSurfaceIceMassKilograms, trialAtmosphere.condensedSurfaceWaterMassKilograms);
        const double trialTargetVolatileEnergy = computeTargetVolatileWithPendingCarbonDioxideJoules(
            trialAtmosphere, clampedCandidate, meanMantleTemperature, 0.0, trialIceMass, clampedPendingCarbonDioxide,
            surface.totalSpatialVegetationCarbonMassKilograms);
        const double requiredCrustEnergyChange = crustHeatCapacity * (clampedCandidate - initialSurfaceTemperature) +
                                                 signedBasaltMassDeltaKilograms * referenceCrustSpecificEnthalpy;
        return requiredCrustEnergyChange + trialTargetVolatileEnergy - storedVolatileEnergy;
    };

    const double residualAtInitial = evaluateCoupledEnergyResidualJoules(initialSurfaceTemperature);
    if (std::abs(residualAtInitial) <= 1.0e-12 * std::max(storedVolatileEnergy, 1.0)) {
        return initialSurfaceTemperature;
    }

    double lowerTemperature = 10.0;
    double upperTemperature = 6000.0;
    if (residualAtInitial > 0.0) {
        upperTemperature = initialSurfaceTemperature;
        if (evaluateCoupledEnergyResidualJoules(lowerTemperature) >= 0.0) {
            return lowerTemperature;
        }
    } else {
        lowerTemperature = initialSurfaceTemperature;
        if (evaluateCoupledEnergyResidualJoules(upperTemperature) <= 0.0) {
            return upperTemperature;
        }
    }

    for (int iteration = 0; iteration < 44; ++iteration) {
        const double midpointTemperature = 0.5 * (lowerTemperature + upperTemperature);
        const double midpointResidual = evaluateCoupledEnergyResidualJoules(midpointTemperature);
        if (midpointResidual >= 0.0) {
            upperTemperature = midpointTemperature;
        } else {
            lowerTemperature = midpointTemperature;
        }
        if ((upperTemperature - lowerTemperature) < 1.0e-8) {
            break;
        }
    }
    return 0.5 * (lowerTemperature + upperTemperature);
}

} // namespace derivean::simulation::columnAtmosphere::detail
