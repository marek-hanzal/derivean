#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"

#include <algorithm>
#include <cmath>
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

} // namespace derivean::engine::seismicMechanics
