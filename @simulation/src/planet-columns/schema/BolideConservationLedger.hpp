#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <cmath>

namespace derivean::simulation::planetColumns {

// Neumaier (1974) compensated scalar accumulator preserving sub-ULP late-epoch increments on cumulative ledgers.
inline void accumulateCompensatedScalar(double& total, double& compensation, double delta) noexcept {
    const double updatedTotal = total + delta;
    if (std::abs(total) >= std::abs(delta)) {
        compensation += (total - updatedTotal) + delta;
    } else {
        compensation += (delta - updatedTotal) + total;
    }
    total = updatedTotal;
}

// Computes exact step delta between two Neumaier-compensated cumulative scalar snapshots without ULP cancellation.
[[nodiscard]] inline double computeCompensatedScalarDelta(double beforeTotal, double beforeCompensation,
                                                          double afterTotal, double afterCompensation) noexcept {
    return (afterTotal - beforeTotal) + (afterCompensation - beforeCompensation);
}

// Cumulative external bolide mass, kinetic-energy partition, enthalpy, and linear/angular momentum conservation ledger.
struct BolideConservationLedger {
    double incomingMassKilograms = 0.0;
    double coreAccretedMassKilograms = 0.0;
    double ironAccretedMassKilograms = 0.0;
    double silicateAccretedMassKilograms = 0.0;
    double volatileAccretedMassKilograms = 0.0;
    double escapedMassKilograms = 0.0;
    double atmosphericEscapeMassKilograms = 0.0;

    double incomingEnthalpyJoules = 0.0;
    double atmosphericHeatingEnergyJoules = 0.0;
    double shockThermalEnergyJoules = 0.0;
    double seismicEnergyJoules = 0.0;
    double ejectaWorkEnergyJoules = 0.0;
    double escapedEnergyJoules = 0.0;
    double atmosphericEscapeKineticEnergyJoules = 0.0;
    double deliveredKineticEnergyJoules = 0.0;

    core::Vector3Double incomingLinearMomentumKilogramMetersPerSecond{};
    core::Vector3Double deliveredLinearMomentumKilogramMetersPerSecond{};
    core::Vector3Double escapedLinearMomentumKilogramMetersPerSecond{};
    double escapedLinearMomentumBoundKilogramMetersPerSecond = 0.0;
    core::Vector3Double incomingAngularMomentumKilogramMetersSquaredPerSecond{};
    core::Vector3Double deliveredAngularMomentumKilogramMetersSquaredPerSecond{};
    core::Vector3Double escapedAngularMomentumKilogramMetersSquaredPerSecond{};

    // Neumaier summation compensation residuals for cumulative mass, energy, and momentum-bound scalars.
    double incomingMassCompensationKilograms = 0.0;
    double coreAccretedMassCompensationKilograms = 0.0;
    double ironAccretedMassCompensationKilograms = 0.0;
    double silicateAccretedMassCompensationKilograms = 0.0;
    double volatileAccretedMassCompensationKilograms = 0.0;
    double escapedMassCompensationKilograms = 0.0;
    double atmosphericEscapeMassCompensationKilograms = 0.0;

    double incomingEnthalpyCompensationJoules = 0.0;
    double atmosphericHeatingEnergyCompensationJoules = 0.0;
    double shockThermalEnergyCompensationJoules = 0.0;
    double seismicEnergyCompensationJoules = 0.0;
    double ejectaWorkEnergyCompensationJoules = 0.0;
    double escapedEnergyCompensationJoules = 0.0;
    double atmosphericEscapeKineticEnergyCompensationJoules = 0.0;
    double deliveredKineticEnergyCompensationJoules = 0.0;
    double escapedLinearMomentumBoundCompensationKilogramMetersPerSecond = 0.0;

    [[nodiscard]] double totalIncomingMassKilograms() const noexcept {
        return incomingMassKilograms + incomingMassCompensationKilograms;
    }

    [[nodiscard]] double totalCoreAccretedMassKilograms() const noexcept {
        return coreAccretedMassKilograms + coreAccretedMassCompensationKilograms;
    }

    [[nodiscard]] double totalIronAccretedMassKilograms() const noexcept {
        return ironAccretedMassKilograms + ironAccretedMassCompensationKilograms;
    }

    [[nodiscard]] double totalSilicateAccretedMassKilograms() const noexcept {
        return silicateAccretedMassKilograms + silicateAccretedMassCompensationKilograms;
    }

    [[nodiscard]] double totalVolatileAccretedMassKilograms() const noexcept {
        return volatileAccretedMassKilograms + volatileAccretedMassCompensationKilograms;
    }

    [[nodiscard]] double totalEscapedMassKilograms() const noexcept {
        return escapedMassKilograms + escapedMassCompensationKilograms;
    }

    [[nodiscard]] double totalAtmosphericEscapeMassKilograms() const noexcept {
        return atmosphericEscapeMassKilograms + atmosphericEscapeMassCompensationKilograms;
    }

    [[nodiscard]] double totalIncomingEnthalpyJoules() const noexcept {
        return incomingEnthalpyJoules + incomingEnthalpyCompensationJoules;
    }

    [[nodiscard]] double totalAtmosphericHeatingEnergyJoules() const noexcept {
        return atmosphericHeatingEnergyJoules + atmosphericHeatingEnergyCompensationJoules;
    }

    [[nodiscard]] double totalShockThermalEnergyJoules() const noexcept {
        return shockThermalEnergyJoules + shockThermalEnergyCompensationJoules;
    }

    [[nodiscard]] double totalSeismicEnergyJoules() const noexcept {
        return seismicEnergyJoules + seismicEnergyCompensationJoules;
    }

    [[nodiscard]] double totalEjectaWorkEnergyJoules() const noexcept {
        return ejectaWorkEnergyJoules + ejectaWorkEnergyCompensationJoules;
    }

    [[nodiscard]] double totalEscapedEnergyJoules() const noexcept {
        return escapedEnergyJoules + escapedEnergyCompensationJoules;
    }

    [[nodiscard]] double totalAtmosphericEscapeKineticEnergyJoules() const noexcept {
        return atmosphericEscapeKineticEnergyJoules + atmosphericEscapeKineticEnergyCompensationJoules;
    }

    [[nodiscard]] double totalDeliveredKineticEnergyJoules() const noexcept {
        return deliveredKineticEnergyJoules + deliveredKineticEnergyCompensationJoules;
    }

    [[nodiscard]] double totalEscapedLinearMomentumBoundKilogramMetersPerSecond() const noexcept {
        return escapedLinearMomentumBoundKilogramMetersPerSecond +
               escapedLinearMomentumBoundCompensationKilogramMetersPerSecond;
    }
};

} // namespace derivean::simulation::planetColumns
