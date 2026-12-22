#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::columnImpacts {

struct ColumnImpactStepSummary {
    std::uint64_t incomingBolideCount = 0U;
    std::uint64_t airburstBolideCount = 0U;
    std::uint64_t solidCrustImpactCount = 0U;
    std::uint64_t moltenTargetImpactCount = 0U;
    std::uint64_t resolvedBasinCount = 0U;
    std::uint64_t subResolutionCraterCount = 0U;
    std::uint64_t plateCrackingImpactCount = 0U;
    std::uint32_t newlyFracturedEdgeCount = 0U;

    double incomingMassKilograms = 0.0;
    double accretedCoreMassKilograms = 0.0;
    double accretedIronMassKilograms = 0.0;
    double accretedSilicateMassKilograms = 0.0;
    double accretedVolatileMassKilograms = 0.0;
    double escapedMassKilograms = 0.0;
    double atmosphericEscapeMassKilograms = 0.0;

    double deliveredKineticEnergyJoules = 0.0;
    double incomingEnthalpyJoules = 0.0;
    double atmosphericHeatingEnergyJoules = 0.0;
    double shockThermalEnergyJoules = 0.0;
    double impactMeltVolumeCubicMeters = 0.0;
    double seismicRadiatedEnergyJoules = 0.0;
    double ejectaAndExcavationEnergyJoules = 0.0;
    double escapedEjectaKineticEnergyJoules = 0.0;
    double atmosphericEscapeKineticEnergyJoules = 0.0;

    double excavatedCrustMassKilograms = 0.0;
    double maximumCraterDiameterMeters = 0.0;
    double maximumCraterExcavationDepthMeters = 0.0;

    core::Vector3Double incomingLinearMomentumKilogramMetersPerSecond{};
    core::Vector3Double deliveredLinearMomentumKilogramMetersPerSecond{};
    core::Vector3Double escapedLinearMomentumKilogramMetersPerSecond{};
    double escapedLinearMomentumBoundKilogramMetersPerSecond = 0.0;
    core::Vector3Double incomingAngularMomentumKilogramMetersSquaredPerSecond{};
    core::Vector3Double deliveredAngularMomentumKilogramMetersSquaredPerSecond{};
    core::Vector3Double escapedAngularMomentumKilogramMetersSquaredPerSecond{};
};

} // namespace derivean::simulation::columnImpacts
