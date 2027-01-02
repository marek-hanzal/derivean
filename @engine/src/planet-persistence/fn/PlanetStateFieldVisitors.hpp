#pragma once

#include "atmosphere-state/schema/PlanetAtmosphereState.hpp"
#include "matter/schema/SurfaceReference.hpp"
#include "planet-columns/schema/BolideConservationLedger.hpp"
#include "planet-columns/schema/PlanetColumnBalance.hpp"
#include "planet-columns/schema/PlanetCoreReservoir.hpp"
#include "planet-columns/schema/PlanetParameters.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "sample-time/schema/SampleTime.hpp"

#include <expected>
#include <string>

namespace derivean::engine::planetPersistence::detail {

template <typename ScalarVisitor, typename BooleanVisitor>
[[nodiscard]] std::expected<void, std::string> visitConfigurationFields(auto& configuration,
                                                                        ScalarVisitor&& visitScalar,
                                                                        BooleanVisitor&& visitBoolean) {
    if (auto status = visitScalar(configuration.seed); !status) {
        return status;
    }
    if (auto status = visitScalar(configuration.surfaceRefinements); !status) {
        return status;
    }
    if (auto status = visitScalar(configuration.stepCount); !status) {
        return status;
    }
    if (auto status = visitScalar(configuration.targetStep); !status) {
        return status;
    }
    if (auto status = visitScalar(configuration.mixingAmplitude); !status) {
        return status;
    }
    if (auto status = visitScalar(configuration.massKilograms); !status) {
        return status;
    }
    if (auto status = visitScalar(configuration.ironMassFraction); !status) {
        return status;
    }
    if (auto status = visitScalar(configuration.potentialTemperatureKelvin); !status) {
        return status;
    }
    if (auto status = visitBoolean(configuration.enableAtmosphere); !status) {
        return status;
    }
    if (auto status = visitBoolean(configuration.enableBiosphere); !status) {
        return status;
    }
    return visitScalar(configuration.initializationMode);
}

template <typename ScalarVisitor, typename BooleanVisitor>
[[nodiscard]] std::expected<void, std::string> visitPlanetParametersFields(auto& parameters,
                                                                           ScalarVisitor&& visitScalar,
                                                                           BooleanVisitor&& visitBoolean) {
    auto applyScalars = [&](auto&... fields) -> std::expected<void, std::string> {
        std::expected<void, std::string> outcome{};
        (void)((outcome = visitScalar(fields), outcome.has_value()) && ...);
        return outcome;
    };
    auto applyBooleans = [&](auto&... fields) -> std::expected<void, std::string> {
        std::expected<void, std::string> outcome{};
        (void)((outcome = visitBoolean(fields), outcome.has_value()) && ...);
        return outcome;
    };
    if (auto status = applyScalars(
            parameters.seed, parameters.subdivisionLevel, parameters.totalMassKilograms, parameters.ironMassFraction,
            parameters.initialPotentialTemperatureKelvin, parameters.mixingAmplitude, parameters.referenceRadiusMeters,
            parameters.surfaceGravityMetersPerSecondSquared, parameters.presentSolarConstantWattsPerSquareMeter,
            parameters.volatileInventoryScale);
        !status) {
        return status;
    }
    return applyBooleans(parameters.uniformInsolationControl, parameters.enableBolideBombardment,
                         parameters.enableAtmosphere, parameters.enableBiosphere);
}

template <typename ScalarVisitor>
[[nodiscard]] std::expected<void, std::string> visitPlanetCoreFields(auto& core, ScalarVisitor&& visitScalar) {
    std::expected<void, std::string> outcome{};
    auto apply = [&](auto&... fields) {
        (void)((outcome = visitScalar(fields), outcome.has_value()) && ...);
    };
    apply(core.massKilograms, core.radiusMeters, core.temperatureKelvin,
          core.specificHeatCapacityJoulesPerKilogramKelvin, core.internalEnergyJoules,
          core.internalEnergyCompensationJoules);
    return outcome;
}

template <typename ScalarVisitor>
[[nodiscard]] std::expected<void, std::string> visitSurfaceReferenceFields(auto& reference,
                                                                           ScalarVisitor&& visitScalar) {
    std::expected<void, std::string> outcome{};
    auto apply = [&](auto&... fields) {
        (void)((outcome = visitScalar(fields), outcome.has_value()) && ...);
    };
    apply(reference.minimumSurfaceRadiusMeters, reference.meanSurfaceRadiusMeters, reference.maximumSurfaceRadiusMeters,
          reference.equalVolumeRadiusMeters, reference.totalVolumeCubicMeters);
    return outcome;
}

template <typename ScalarVisitor>
[[nodiscard]] std::expected<void, std::string> visitPlanetAtmosphereFields(auto& atmosphere,
                                                                           ScalarVisitor&& visitScalar) {
    std::expected<void, std::string> outcome{};
    auto apply = [&](auto&... fields) {
        (void)((outcome = visitScalar(fields), outcome.has_value()) && ...);
    };
    apply(atmosphere.mantleWaterMassKilograms, atmosphere.mantleCarbonDioxideMassKilograms,
          atmosphere.mantleNitrogenMassKilograms, atmosphere.mantleSaltMassKilograms,
          atmosphere.crustCarbonateCarbonDioxideMassKilograms, atmosphere.condensedSurfaceWaterMassKilograms,
          atmosphere.dissolvedSurfaceSaltMassKilograms, atmosphere.dissolvedSurfaceCarbonateMassKilograms,
          atmosphere.dissolvedSurfaceSilicaMassKilograms, atmosphere.atmosphericWaterVaporMassKilograms,
          atmosphere.atmosphericCarbonDioxideMassKilograms, atmosphere.atmosphericNitrogenMassKilograms,
          atmosphere.atmosphericOxygenMassKilograms, atmosphere.atmosphericSilicateVaporMassKilograms,
          atmosphere.buriedOrganicCarbonMassKilograms, atmosphere.crustalOxidizedOxygenMassKilograms,
          atmosphere.volatileAndAtmosphereInternalEnergyJoules, atmosphere.cumulativeEscapedWaterMassKilograms,
          atmosphere.cumulativeEscapedCarbonDioxideMassKilograms, atmosphere.cumulativeEscapedNitrogenMassKilograms,
          atmosphere.cumulativeEscapedOxygenMassKilograms, atmosphere.cumulativeEscapedSilicateVaporMassKilograms,
          atmosphere.cumulativeEscapedAtmosphericEnergyJoules, atmosphere.cumulativeBolideDeliveredWaterMassKilograms,
          atmosphere.cumulativeBolideDeliveredCarbonDioxideMassKilograms,
          atmosphere.cumulativeBolideDeliveredNitrogenMassKilograms, atmosphere.surfacePressurePascals,
          atmosphere.waterVaporPartialPressurePascals, atmosphere.carbonDioxidePartialPressurePascals,
          atmosphere.nitrogenPartialPressurePascals, atmosphere.oxygenPartialPressurePascals,
          atmosphere.silicateVaporPartialPressurePascals, atmosphere.ozoneColumnDobsonUnits,
          atmosphere.meanMolarMassKilogramsPerMole, atmosphere.scaleHeightMeters, atmosphere.infraredOpticalDepth,
          atmosphere.greenhouseBlanketingFactor, atmosphere.effectiveBondAlbedo, atmosphere.steamSaturationFraction,
          atmosphere.silicateCondensateFraction, atmosphere.minimumObservedMagmaOceanFraction,
          atmosphere.lastEquilibratedMantleTemperatureKelvin);
    return outcome;
}

template <typename ScalarVisitor, typename Vector3Visitor>
[[nodiscard]] std::expected<void, std::string> visitBolideLedgerFields(auto& ledger, ScalarVisitor&& visitScalar,
                                                                       Vector3Visitor&& visitVector3) {
    std::expected<void, std::string> outcome{};
    auto applyScalars = [&](auto&... fields) {
        (void)((outcome = visitScalar(fields), outcome.has_value()) && ...);
    };
    auto applyVectors = [&](auto&... fields) {
        (void)((outcome = visitVector3(fields), outcome.has_value()) && ...);
    };
    applyScalars(ledger.incomingMassKilograms, ledger.coreAccretedMassKilograms, ledger.ironAccretedMassKilograms,
                 ledger.silicateAccretedMassKilograms, ledger.volatileAccretedMassKilograms,
                 ledger.escapedMassKilograms, ledger.atmosphericEscapeMassKilograms, ledger.incomingEnthalpyJoules,
                 ledger.atmosphericHeatingEnergyJoules, ledger.shockThermalEnergyJoules, ledger.seismicEnergyJoules,
                 ledger.ejectaWorkEnergyJoules, ledger.escapedEnergyJoules, ledger.atmosphericEscapeKineticEnergyJoules,
                 ledger.deliveredKineticEnergyJoules, ledger.escapedLinearMomentumBoundKilogramMetersPerSecond,
                 ledger.incomingMassCompensationKilograms, ledger.coreAccretedMassCompensationKilograms,
                 ledger.ironAccretedMassCompensationKilograms, ledger.silicateAccretedMassCompensationKilograms,
                 ledger.volatileAccretedMassCompensationKilograms, ledger.escapedMassCompensationKilograms,
                 ledger.atmosphericEscapeMassCompensationKilograms, ledger.incomingEnthalpyCompensationJoules,
                 ledger.atmosphericHeatingEnergyCompensationJoules, ledger.shockThermalEnergyCompensationJoules,
                 ledger.seismicEnergyCompensationJoules, ledger.ejectaWorkEnergyCompensationJoules,
                 ledger.escapedEnergyCompensationJoules, ledger.atmosphericEscapeKineticEnergyCompensationJoules,
                 ledger.deliveredKineticEnergyCompensationJoules,
                 ledger.escapedLinearMomentumBoundCompensationKilogramMetersPerSecond);
    if (!outcome) {
        return outcome;
    }
    applyVectors(ledger.incomingLinearMomentumKilogramMetersPerSecond,
                 ledger.deliveredLinearMomentumKilogramMetersPerSecond,
                 ledger.escapedLinearMomentumKilogramMetersPerSecond,
                 ledger.incomingAngularMomentumKilogramMetersSquaredPerSecond,
                 ledger.deliveredAngularMomentumKilogramMetersSquaredPerSecond,
                 ledger.escapedAngularMomentumKilogramMetersSquaredPerSecond);
    return outcome;
}

template <typename ScalarVisitor, typename Vector3Visitor>
[[nodiscard]] std::expected<void, std::string> visitPlanetColumnBalanceFields(auto& balance,
                                                                              ScalarVisitor&& visitScalar,
                                                                              Vector3Visitor&& visitVector3) {
    std::expected<void, std::string> outcome{};
    auto applyScalars = [&](auto&... fields) {
        (void)((outcome = visitScalar(fields), outcome.has_value()) && ...);
    };
    applyScalars(
        balance.coreMassKilograms, balance.surfaceIronMassKilograms, balance.mantleMassKilograms,
        balance.basaltMassKilograms, balance.felsicMassKilograms, balance.crustalPoreFluidMassKilograms,
        balance.spatialEvaporiteMassKilograms, balance.dissolvedSurfaceSaltMassKilograms,
        balance.mantleSaltMassKilograms, balance.crustalPoreCarbonateSoluteMassKilograms,
        balance.crustalPoreSilicaAndIronSoluteMassKilograms, balance.crustalPoreHaliteSoluteMassKilograms,
        balance.dissolvedSurfaceCarbonateMassKilograms, balance.dissolvedSurfaceSilicaMassKilograms,
        balance.boundCarbonateCationMassKilograms, balance.waterMassKilograms, balance.surfaceIceMassKilograms,
        balance.continentalIceMassKilograms, balance.seaIceAreaFraction, balance.atmosphereGasMassKilograms,
        balance.atmosphericOxygenMassKilograms, balance.atmosphericSilicateVaporMassKilograms,
        balance.mantleVolatileMassKilograms, balance.crustCarbonateMassKilograms,
        balance.spatialCrustCarbonateMassKilograms, balance.spatialVegetationCarbonMassKilograms,
        balance.buriedOrganicCarbonMassKilograms, balance.crustalOxidizedOxygenMassKilograms,
        balance.condensedSurfaceWaterMassKilograms, balance.totalConservedWaterMassKilograms,
        balance.totalConservedCarbonDioxideMassKilograms, balance.totalConservedElementalCarbonMassKilograms,
        balance.totalConservedRedoxOxygenMassKilograms, balance.totalConservedNitrogenMassKilograms,
        balance.totalConservedEvaporiteSaltMassKilograms, balance.cumulativeEscapedWaterMassKilograms,
        balance.cumulativeEscapedCarbonDioxideMassKilograms, balance.cumulativeEscapedNitrogenMassKilograms,
        balance.cumulativeEscapedOxygenMassKilograms, balance.cumulativeEscapedSilicateVaporMassKilograms,
        balance.cumulativeBolideDeliveredWaterMassKilograms,
        balance.cumulativeBolideDeliveredCarbonDioxideMassKilograms,
        balance.cumulativeBolideDeliveredNitrogenMassKilograms, balance.totalMassKilograms,
        balance.coreInternalEnergyJoules, balance.coreInternalEnergyCompensationJoules,
        balance.mantleInternalEnergyJoules, balance.mantleInternalEnergyCompensationJoules,
        balance.crustInternalEnergyJoules, balance.crustInternalEnergyCompensationJoules,
        balance.volatileAndAtmosphereInternalEnergyJoules, balance.cumulativeEscapedAtmosphericEnergyJoules,
        balance.totalInternalEnergyJoules, balance.lithosphericGravitationalPotentialEnergyJoules,
        balance.lithosphericGravitationalPotentialEnergyCompensationJoules, balance.lithosphericKineticEnergyJoules,
        balance.mantleKineticEnergyJoules, balance.totalMechanicalEnergyJoules, balance.totalEnergyJoules,
        balance.cumulativeRadiatedEnergyJoules, balance.cumulativeRadiatedEnergyCompensationJoules,
        balance.cumulativeSolarInputEnergyJoules, balance.cumulativeSolarInputEnergyCompensationJoules,
        balance.cumulativeRadiogenicHeatJoules, balance.cumulativeRadiogenicHeatCompensationJoules,
        balance.cumulativeMechanicalToInternalWorkJoules, balance.cumulativeMechanicalToInternalWorkCompensationJoules,
        balance.cumulativeViscousMechanicalDissipationJoules,
        balance.cumulativeViscousMechanicalDissipationCompensationJoules,
        balance.cumulativeBuoyancyMechanicalWorkJoules, balance.cumulativeBuoyancyMechanicalWorkCompensationJoules,
        balance.cumulativeSegregatedCoreIronMassKilograms,
        balance.cumulativeSegregatedCoreIronMassCompensationKilograms, balance.surfaceAtmosphericPressurePascals,
        balance.totalAbsoluteBasalHeatPowerWatts, balance.totalNetSurfaceHeatPowerWatts, balance.maximumCrustAgeSeconds,
        balance.minimumSurfaceTemperatureKelvin, balance.meanSurfaceTemperatureKelvin,
        balance.maximumSurfaceTemperatureKelvin, balance.meanMantleTemperatureKelvin, balance.minimumElevationMeters,
        balance.maximumElevationMeters);
    if (!outcome) {
        return outcome;
    }
    return visitBolideLedgerFields(balance.bolideLedger, visitScalar, visitVector3);
}

} // namespace derivean::engine::planetPersistence::detail
