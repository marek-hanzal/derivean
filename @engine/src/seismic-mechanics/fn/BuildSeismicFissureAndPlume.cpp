// Cohesive coseismic fissure, donor-backed melt withdrawal/rollback, and volumetric plume builder (325 lines):
// derives fissure geometry, physical peak temperatures, and orthonormal east/up/south plume boxes.
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"

#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::seismicMechanics {

double computeNewmarkCriticalAccelerationRatio(double slopeAngleRadians, double internalFrictionCoefficient,
                                               double effectiveCohesionPascals,
                                               double rockDensityKilogramsPerCubicMeter,
                                               double surfaceGravityMetersPerSecondSquared,
                                               double slabThicknessMeters) noexcept {
    const double clampedSlope = std::clamp(slopeAngleRadians, 0.0, 0.49 * std::numbers::pi);
    const double cosineSlope = std::max(std::cos(clampedSlope), 0.05);
    const double frictionalTerm = (std::max(internalFrictionCoefficient, 0.1) - std::tan(clampedSlope)) * cosineSlope;
    if (!(effectiveCohesionPascals > 0.0)) {
        return frictionalTerm;
    }
    const double safeUnitWeight =
        std::max(rockDensityKilogramsPerCubicMeter, 500.0) * std::max(surfaceGravityMetersPerSecondSquared, 0.1);
    const double safeThickness = std::clamp(slabThicknessMeters, 0.5, 10.0);
    const double cohesiveTerm = effectiveCohesionPascals / (safeUnitWeight * safeThickness * cosineSlope);
    return std::max(0.0, frictionalTerm + cohesiveTerm);
}

double computeBrittleFissureFloorAreaSquareMeters(double momentMagnitude) noexcept {
    const double magnitudeScale = std::clamp((momentMagnitude - 3.0) / 3.0, 0.25, 1.5);
    const double halfLengthMeters = std::clamp(12.0 + 14.0 * magnitudeScale, 12.0, 32.0);
    const double maximumHalfWidthMeters = std::clamp(0.85 + 0.75 * magnitudeScale, 0.75, 2.0);
    const double branchHalfLengthMeters = 0.42 * halfLengthMeters;
    const double mainCleftArea = std::numbers::pi * halfLengthMeters * maximumHalfWidthMeters * 0.5;
    const double branchCleftArea = std::numbers::pi * branchHalfLengthMeters * (0.72 * maximumHalfWidthMeters) * 0.5;
    return std::max(mainCleftArea + branchCleftArea, 1.0);
}

ConservedFissureMeltTransaction withdrawSubsurfaceMeltFromDonorLedger(
    std::unordered_map<std::uint32_t, SubsurfaceMeltDonorReservoir>& donorLedger,
    const AuthoritativeMeltAvailabilitySample& meltAvailability, double fissureFloorAreaSquareMeters) {
    ConservedFissureMeltTransaction transaction{};
    if (!meltAvailability.hasAuthoritativeShallowMelt ||
        !(meltAvailability.meltTemperatureKelvin >= meltAvailability.solidusTemperatureKelvin) ||
        !(meltAvailability.initialTransferableMeltVolumeCubicMeters > 1.0e-9) ||
        !(meltAvailability.initialTransferableMeltMassKilograms > 1.0e-9)) {
        return transaction;
    }

    const std::uint32_t donorKey = meltAvailability.donorCellIndex;
    auto iterator = donorLedger.find(donorKey);
    if (iterator == donorLedger.end()) {
        SubsurfaceMeltDonorReservoir initialReservoir{
            .donorCellIndex = donorKey,
            .initialVolumeCubicMeters = meltAvailability.initialTransferableMeltVolumeCubicMeters,
            .remainingVolumeCubicMeters = meltAvailability.initialTransferableMeltVolumeCubicMeters,
            .initialMassKilograms = meltAvailability.initialTransferableMeltMassKilograms,
            .remainingMassKilograms = meltAvailability.initialTransferableMeltMassKilograms,
            .initialEnthalpyJoules = meltAvailability.initialTransferableMeltEnthalpyJoules,
            .remainingEnthalpyJoules = meltAvailability.initialTransferableMeltEnthalpyJoules,
            .meltTemperatureKelvin = meltAvailability.meltTemperatureKelvin,
            .solidusTemperatureKelvin = meltAvailability.solidusTemperatureKelvin,
            .liquidusTemperatureKelvin = meltAvailability.liquidusTemperatureKelvin,
            .densityKilogramsPerCubicMeter = meltAvailability.densityKilogramsPerCubicMeter,
            .specificHeatJoulesPerKilogramKelvin = meltAvailability.specificHeatJoulesPerKilogramKelvin,
            .latentHeatOfFusionJoulesPerKilogram = meltAvailability.latentHeatOfFusionJoulesPerKilogram,
            .liquidMassFraction = meltAvailability.liquidMassFraction,
        };
        iterator = donorLedger.emplace(donorKey, initialReservoir).first;
    }

    SubsurfaceMeltDonorReservoir& reservoir = iterator->second;
    if (!(reservoir.remainingVolumeCubicMeters > 1.0e-9) || !(reservoir.remainingMassKilograms > 1.0e-9)) {
        reservoir.remainingVolumeCubicMeters = 0.0;
        reservoir.remainingMassKilograms = 0.0;
        reservoir.remainingEnthalpyJoules = 0.0;
        return transaction;
    }

    const double safeFloorAreaSquareMeters = std::max(fissureFloorAreaSquareMeters, 1.0);
    const double targetFillDepthMeters = std::clamp(meltAvailability.availableMeltThicknessMeters, 0.25, 1.0);
    const double requestedVolumeCubicMeters = safeFloorAreaSquareMeters * targetFillDepthMeters;
    const bool exhaustsReservoir = requestedVolumeCubicMeters >= reservoir.remainingVolumeCubicMeters - 1.0e-9;

    const double withdrawnVolumeCubicMeters =
        exhaustsReservoir ? reservoir.remainingVolumeCubicMeters : requestedVolumeCubicMeters;
    const double withdrawalFraction =
        exhaustsReservoir ? 1.0 : (withdrawnVolumeCubicMeters / reservoir.remainingVolumeCubicMeters);
    const double withdrawnMassKilograms =
        exhaustsReservoir ? reservoir.remainingMassKilograms : (reservoir.remainingMassKilograms * withdrawalFraction);
    const double withdrawnEnthalpyJoules = exhaustsReservoir ? reservoir.remainingEnthalpyJoules
                                                             : (reservoir.remainingEnthalpyJoules * withdrawalFraction);

    if (exhaustsReservoir) {
        reservoir.remainingVolumeCubicMeters = 0.0;
        reservoir.remainingMassKilograms = 0.0;
        reservoir.remainingEnthalpyJoules = 0.0;
    } else {
        reservoir.remainingVolumeCubicMeters =
            std::max(0.0, reservoir.remainingVolumeCubicMeters - withdrawnVolumeCubicMeters);
        reservoir.remainingMassKilograms = std::max(0.0, reservoir.remainingMassKilograms - withdrawnMassKilograms);
        reservoir.remainingEnthalpyJoules = std::max(0.0, reservoir.remainingEnthalpyJoules - withdrawnEnthalpyJoules);
    }

    transaction.donorCellIndex = donorKey;
    transaction.authorized = withdrawnVolumeCubicMeters > 0.0 && withdrawnMassKilograms > 0.0;
    transaction.withdrawnVolumeCubicMeters = withdrawnVolumeCubicMeters;
    transaction.withdrawnMassKilograms = withdrawnMassKilograms;
    transaction.withdrawnEnthalpyJoules = withdrawnEnthalpyJoules;
    transaction.meltTemperatureKelvin = reservoir.meltTemperatureKelvin;
    transaction.solidusTemperatureKelvin = reservoir.solidusTemperatureKelvin;
    transaction.liquidusTemperatureKelvin = reservoir.liquidusTemperatureKelvin;
    transaction.densityKilogramsPerCubicMeter = reservoir.densityKilogramsPerCubicMeter;
    transaction.specificHeatJoulesPerKilogramKelvin = reservoir.specificHeatJoulesPerKilogramKelvin;
    transaction.latentHeatOfFusionJoulesPerKilogram = reservoir.latentHeatOfFusionJoulesPerKilogram;
    transaction.liquidMassFraction = reservoir.liquidMassFraction;
    transaction.derivedFissureFillDepthMeters =
        std::clamp(withdrawnVolumeCubicMeters / safeFloorAreaSquareMeters, 0.0, 1.0);
    return transaction;
}

void rollbackSubsurfaceMeltToDonorLedger(std::unordered_map<std::uint32_t, SubsurfaceMeltDonorReservoir>& donorLedger,
                                         const ConservedFissureMeltTransaction& transaction) {
    if (!transaction.authorized || !(transaction.withdrawnVolumeCubicMeters > 0.0) ||
        !(transaction.withdrawnMassKilograms > 0.0)) {
        return;
    }
    const auto iterator = donorLedger.find(transaction.donorCellIndex);
    if (iterator == donorLedger.end()) {
        return;
    }
    SubsurfaceMeltDonorReservoir& reservoir = iterator->second;
    reservoir.remainingVolumeCubicMeters =
        std::min(reservoir.initialVolumeCubicMeters,
                 reservoir.remainingVolumeCubicMeters + transaction.withdrawnVolumeCubicMeters);
    reservoir.remainingMassKilograms =
        std::min(reservoir.initialMassKilograms, reservoir.remainingMassKilograms + transaction.withdrawnMassKilograms);
    reservoir.remainingEnthalpyJoules =
        std::min(reservoir.initialEnthalpyJoules,
                 reservoir.remainingEnthalpyJoules + std::max(transaction.withdrawnEnthalpyJoules, 0.0));
}

PersistentSeismicFissureEdit buildBrittleSeismicFissureEdit(
    std::uint64_t eventIdentifier, const surfaceBolides::ExactBolideTimestamp& ruptureTimestamp,
    const glm::dvec3& centerDirectionUnit, const glm::dvec3& strikeAxisUnit, double planetRadiusMeters,
    double momentMagnitude, const LocalCrustalElasticProperties& elasticProperties,
    const AuthoritativeMeltAvailabilitySample& meltAvailability,
    const ConservedFissureMeltTransaction* conservedMeltTransaction) noexcept {
    const glm::dvec3 normalUnit = glm::normalize(centerDirectionUnit);
    const glm::dvec3 projectedStrike = strikeAxisUnit - glm::dot(strikeAxisUnit, normalUnit) * normalUnit;
    const glm::dvec3 reference = std::abs(normalUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 strikeUnit = glm::length(projectedStrike) > 1.0e-6
                                      ? glm::normalize(projectedStrike)
                                      : glm::normalize(glm::cross(reference, normalUnit));
    const glm::dvec3 crossUnit = glm::normalize(glm::cross(normalUnit, strikeUnit));
    const double safeRadius = std::max(planetRadiusMeters, 10'000.0);
    const double magnitudeScale = std::clamp((momentMagnitude - 3.0) / 3.0, 0.25, 1.5);
    const double halfLengthMeters = std::clamp(12.0 + 14.0 * magnitudeScale, 12.0, 32.0);
    const double maximumHalfWidthMeters = std::clamp(0.85 + 0.75 * magnitudeScale, 0.75, 2.0);
    const double maximumDepthMeters = std::clamp(2.25 + 1.75 * magnitudeScale, 2.0, 4.5);
    const double branchHalfLengthMeters = 0.42 * halfLengthMeters;
    const double boundingRadiusMeters = halfLengthMeters + maximumHalfWidthMeters * 2.5 + 3.0;
    const double angularExtentRadians = std::min(boundingRadiusMeters / safeRadius, std::numbers::pi);
    const std::uint64_t roughnessSeed =
        simulation::crustalImpacts::advanceDeterministicImpactHash(eventIdentifier ^ 0xF15504EULL);

    const bool hasConservedTransaction = conservedMeltTransaction != nullptr;
    const bool emergentMelt =
        hasConservedTransaction
            ? (conservedMeltTransaction->authorized && conservedMeltTransaction->withdrawnMassKilograms > 0.0 &&
               conservedMeltTransaction->derivedFissureFillDepthMeters > 0.0 &&
               conservedMeltTransaction->meltTemperatureKelvin >= conservedMeltTransaction->solidusTemperatureKelvin)
            : (meltAvailability.hasAuthoritativeShallowMelt &&
               meltAvailability.meltTemperatureKelvin >= meltAvailability.solidusTemperatureKelvin &&
               meltAvailability.availableMeltThicknessMeters > 0.0);
    const double emergentMeltTemperatureKelvin =
        emergentMelt ? (hasConservedTransaction ? conservedMeltTransaction->meltTemperatureKelvin
                                                : meltAvailability.meltTemperatureKelvin)
                     : 0.0;
    const double emergentMeltFillDepthMeters =
        emergentMelt ? (hasConservedTransaction ? conservedMeltTransaction->derivedFissureFillDepthMeters
                                                : std::clamp(meltAvailability.availableMeltThicknessMeters, 0.25, 1.0))
                     : 0.0;
    double radiativeCoolingRate = 0.0;
    if (emergentMelt) {
        constexpr double effectiveCrustMeters = 0.012;
        const double meltDensity = hasConservedTransaction ? conservedMeltTransaction->densityKilogramsPerCubicMeter
                                                           : meltAvailability.densityKilogramsPerCubicMeter;
        const double meltSpecificHeat = hasConservedTransaction
                                            ? conservedMeltTransaction->specificHeatJoulesPerKilogramKelvin
                                            : meltAvailability.specificHeatJoulesPerKilogramKelvin;
        // Exact Stefan-Boltzmann radiative cooling rate k = (epsilon * sigma) / (rho * c_p * d) for
        // dT/dt = -k * (T^4 - T_amb^4), matching evaluateRadiativelyCooledTemperatureKelvin identically.
        radiativeCoolingRate =
            (meltAvailability.thermalEmissivity *
             surfaceBolides::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth) /
            (std::max(meltDensity, 1000.0) * std::max(meltSpecificHeat, 300.0) * effectiveCrustMeters);
    }

    const glm::vec3 wallAlbedo =
        glm::clamp(elasticProperties.surfaceMatteAlbedoRgb * 0.65f, glm::vec3{0.045f}, glm::vec3{0.24f});
    const glm::vec3 floorAlbedo = emergentMelt ? meltAvailability.meltMatteAlbedoRgb
                                               : glm::clamp(wallAlbedo * 0.72f, glm::vec3{0.038f}, glm::vec3{0.18f});
    return PersistentSeismicFissureEdit{
        .eventIdentifier = eventIdentifier,
        .ruptureTimestamp = ruptureTimestamp,
        .centerDirectionUnit = normalUnit,
        .strikeAxisUnit = strikeUnit,
        .crossAxisUnit = crossUnit,
        .boundingCenterDirection = {normalUnit.x, normalUnit.y, normalUnit.z},
        .planetRadiusMeters = safeRadius,
        .boundingRadiusMeters = boundingRadiusMeters,
        .minimumNormalDot = std::cos(angularExtentRadians),
        .halfLengthMeters = halfLengthMeters,
        .maximumHalfWidthMeters = maximumHalfWidthMeters,
        .maximumDepthMeters = maximumDepthMeters,
        .branchStartNormalizedAlong = (roughnessSeed & 1U) ? 0.18 : -0.18,
        .branchHalfLengthMeters = branchHalfLengthMeters,
        .branchAngleRadians = (roughnessSeed & 2U) ? 0.46 : -0.46,
        .roughnessSeed = roughnessSeed,
        .fracturedWallMatteAlbedoRgb = wallAlbedo,
        .floorMatteAlbedoRgb = floorAlbedo,
        .hasEmergentMelt = emergentMelt,
        .emergentMeltInitialTemperatureKelvin = emergentMeltTemperatureKelvin,
        .ambientFloorTemperatureKelvin = std::max(meltAvailability.surfaceSkinTemperatureKelvin, 120.0),
        .radiativeCoolingRateCoefficient = radiativeCoolingRate,
        .emergentMeltFillDepthMeters = emergentMeltFillDepthMeters,
    };
}

VolumetricPlumeInstance buildImpactVolumetricPlumeInstance(
    const surfaceBolides::UpcomingBolideForecast& forecast, const glm::dvec3& impactGroundWorldPositionMeters,
    const glm::vec3& targetMatteAlbedoRgb, double peakShockTemperatureKelvin,
    double surfaceGravityMetersPerSecondSquared, double atmosphericPressureScale, bool hitMobileLiquid) noexcept {
    const glm::dvec3 upUnit = glm::normalize(impactGroundWorldPositionMeters);
    const glm::dvec3 reference = std::abs(upUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 eastUnit = glm::normalize(glm::cross(reference, upUnit));
    const glm::dvec3 southUnit = glm::cross(eastUnit, upUnit);
    const double rimRadius = std::max(static_cast<double>(forecast.predictedCrater.rimRadiusMeters),
                                      4.5 * std::max(forecast.projectileDiameterMeters, 1.0));
    const float characteristicRadius = static_cast<float>(std::clamp(rimRadius * 1.15, 8.0, 95.0));
    const float characteristicHeight = static_cast<float>(std::clamp(rimRadius * 1.45, 12.0, 120.0));
    const float lifetimeSeconds = static_cast<float>(
        std::clamp(2.8 + 0.025 * rimRadius + 1.2 * std::clamp(atmosphericPressureScale, 0.0, 2.0), 2.8, 6.0));
    const glm::vec3 plumeAlbedo = hitMobileLiquid
                                      ? glm::vec3{0.08f, 0.055f, 0.042f}
                                      : glm::clamp(targetMatteAlbedoRgb * 1.12f, glm::vec3{0.08f}, glm::vec3{0.34f});
    // Strictly physical impact shock temperature: zero artificial glow floor on cold inputs.
    const double physicalShockTemperatureKelvin =
        std::isfinite(peakShockTemperatureKelvin) ? std::clamp(peakShockTemperatureKelvin, 0.0, 4500.0) : 0.0;

    return VolumetricPlumeInstance{
        .worldCenterMeters = impactGroundWorldPositionMeters,
        .localUpUnit = upUnit,
        .localEastUnit = eastUnit,
        .localSouthUnit = southUnit,
        .plumeKind = VolumetricPlumeKind::ImpactPlasmaAndCurtain,
        .elapsedAgeSeconds = 0.0f,
        .totalLifetimeSeconds = lifetimeSeconds,
        .characteristicRadiusMeters = characteristicRadius,
        .characteristicHeightMeters = characteristicHeight,
        .peakTemperatureKelvin = static_cast<float>(physicalShockTemperatureKelvin),
        .surfaceGravityMetersPerSecondSquared =
            static_cast<float>(std::clamp(surfaceGravityMetersPerSecondSquared, 0.5, 50.0)),
        .atmosphericPressureScale = static_cast<float>(std::max(atmosphericPressureScale, 0.0)),
        .dustDensityScale = hitMobileLiquid ? 0.90f : 1.15f,
        .emergentMeltGlowTemperatureKelvin = (hitMobileLiquid && physicalShockTemperatureKelvin > 0.0)
                                                 ? static_cast<float>(physicalShockTemperatureKelvin)
                                                 : 0.0f,
        .dustMatteAlbedoRgb = plumeAlbedo,
        .randomSeed = static_cast<std::uint32_t>(forecast.eventIdentifier & 0xFFFFFFFFULL),
    };
}

VolumetricPlumeInstance buildFissureVolumetricPlumeInstance(const PersistentSeismicFissureEdit& fissure,
                                                            const glm::dvec3& groundWorldPositionMeters,
                                                            double surfaceGravityMetersPerSecondSquared,
                                                            double atmosphericPressureScale) noexcept {
    // Suspended fissure rock dust requires atmospheric gas drag above sub-millibar ballistic settling
    // (atmosphericDustSuspensionFactor > minimumAtmosphericDustSuspensionFactor); genuine magmatic degassing vapor
    // remains active even in vacuum when emergent melt is present.
    const double safePressureScale =
        std::isfinite(atmosphericPressureScale) ? std::max(atmosphericPressureScale, 0.0) : 0.0;
    const double normalizedSuspensionFactor = computeNormalizedAtmosphericDustSuspensionFactor(safePressureScale);
    if (!fissure.hasEmergentMelt && !(normalizedSuspensionFactor > 0.0)) {
        return VolumetricPlumeInstance{};
    }
    const float lifetimeSeconds = fissure.hasEmergentMelt ? 8.5f : static_cast<float>(5.0 * normalizedSuspensionFactor);
    const float densityScale = fissure.hasEmergentMelt ? static_cast<float>(0.85 + 0.20 * normalizedSuspensionFactor)
                                                       : static_cast<float>(0.85 * normalizedSuspensionFactor);
    // crossAxisUnit = cross(centerDirectionUnit, strikeAxisUnit) = cross(up, east) = -south,
    // so localSouthUnit = -crossAxisUnit guarantees right-handed det(east, up, south) == +1.
    return VolumetricPlumeInstance{
        .worldCenterMeters = groundWorldPositionMeters,
        .localUpUnit = fissure.centerDirectionUnit,
        .localEastUnit = fissure.strikeAxisUnit,
        .localSouthUnit = -fissure.crossAxisUnit,
        .plumeKind = VolumetricPlumeKind::FissureDustAndVapor,
        .elapsedAgeSeconds = 0.0f,
        .totalLifetimeSeconds = lifetimeSeconds,
        .characteristicRadiusMeters = static_cast<float>(fissure.halfLengthMeters),
        .characteristicHeightMeters = static_cast<float>(std::clamp(0.45 * fissure.halfLengthMeters, 6.0, 18.0)),
        .peakTemperatureKelvin =
            fissure.hasEmergentMelt ? static_cast<float>(fissure.emergentMeltInitialTemperatureKelvin) : 0.0f,
        .surfaceGravityMetersPerSecondSquared =
            static_cast<float>(std::clamp(surfaceGravityMetersPerSecondSquared, 0.5, 50.0)),
        .atmosphericPressureScale = static_cast<float>(safePressureScale),
        .dustDensityScale = densityScale,
        .emergentMeltGlowTemperatureKelvin =
            fissure.hasEmergentMelt ? static_cast<float>(fissure.emergentMeltInitialTemperatureKelvin) : 0.0f,
        .dustMatteAlbedoRgb =
            glm::clamp(fissure.fracturedWallMatteAlbedoRgb * 1.15f, glm::vec3{0.07f}, glm::vec3{0.30f}),
        .randomSeed = static_cast<std::uint32_t>(fissure.roughnessSeed & 0xFFFFFFFFULL),
    };
}

} // namespace derivean::engine::seismicMechanics
