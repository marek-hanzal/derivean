// Internal secant-accelerated fixed-point helper for local column mechanical-to-internal energy reconciliation.
#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::planetColumns::detail {

inline void accumulateCompensatedPair(double& sumInOut, double& compensationInOut, double value) noexcept {
    world::CompensatedSum compensated{
        .sum = sumInOut,
        .remainder = compensationInOut,
    };
    world::accumulate(compensated, value);
    sumInOut = compensated.sum;
    compensationInOut = compensated.remainder;
}

struct ReconciledMantleEnergyFixedPoint {
    double mantleEnergyDeltaJoules = 0.0;
    double lastEvaluatedMantleEnergyJoules = -1.0;
    double lastEvaluatedGravitationalPotentialJoules = 0.0;
};

// Solves deltaE + (U_GPE(T_m(E_0 + deltaE)) - U_before) + deltaK = 0 using safeguarded secant-accelerated fixed-point
// iteration (1-2 evaluations instead of 5-6 Picard sweeps) with exact clamp and Picard fallback semantics.
[[nodiscard]] inline ReconciledMantleEnergyFixedPoint solveMantleMechanicalEnergyFixedPoint(
    PlanetColumns& columns, std::uint32_t columnIndex, double cellAreaSquareMeters, double mantleMassKilograms,
    double baseMantleEnergyJoules, double beforeGravitationalPotential, double deltaKineticEnergy,
    double initialDeltaMechanical, double convergenceScaleJoules,
    double minimumAllowedMantleEnergyDeltaJoules) noexcept {
    double previousEnergyDeltaJoules = 0.0;
    double previousResidualJoules = initialDeltaMechanical;
    double mantleEnergyDeltaJoules = -initialDeltaMechanical;
    double lastEvaluatedMantleEnergyJoules = -1.0;
    double lastEvaluatedGravitationalPotentialJoules = 0.0;

    for (std::uint32_t iteration = 0U; iteration < 6U; ++iteration) {
        const double trialMantleEnergyDeltaJoules =
            std::max(mantleEnergyDeltaJoules, minimumAllowedMantleEnergyDeltaJoules);
        const double trialMantleEnergy = baseMantleEnergyJoules + trialMantleEnergyDeltaJoules;
        columns.mantleTemperatureKelvin[columnIndex] =
            invertMantleSpecificEnthalpy(trialMantleEnergy / mantleMassKilograms).temperatureKelvin;
        const double updatedGravitationalPotential =
            cellAreaSquareMeters *
            computeColumnLithosphericGravitationalPotentialEnergyPerSquareMeter(columns, columnIndex);
        lastEvaluatedMantleEnergyJoules = trialMantleEnergy;
        lastEvaluatedGravitationalPotentialJoules = updatedGravitationalPotential;
        const double nextPicardDeltaJoules =
            -((updatedGravitationalPotential - beforeGravitationalPotential) + deltaKineticEnergy);
        const double currentResidualJoules = trialMantleEnergyDeltaJoules - nextPicardDeltaJoules;
        if (trialMantleEnergyDeltaJoules == minimumAllowedMantleEnergyDeltaJoules &&
            nextPicardDeltaJoules <= minimumAllowedMantleEnergyDeltaJoules) {
            mantleEnergyDeltaJoules = nextPicardDeltaJoules;
            break;
        }
        if (std::abs(currentResidualJoules) <= 1.0e-15 * convergenceScaleJoules) {
            mantleEnergyDeltaJoules = nextPicardDeltaJoules;
            break;
        }
        double nextEnergyDeltaJoules = nextPicardDeltaJoules;
        const double deltaSpan = trialMantleEnergyDeltaJoules - previousEnergyDeltaJoules;
        if (std::abs(deltaSpan) > 0.0) {
            const double secantSlope = (currentResidualJoules - previousResidualJoules) / deltaSpan;
            if (std::isfinite(secantSlope) && secantSlope > 0.5 && secantSlope < 2.0) {
                const double secantCandidate = trialMantleEnergyDeltaJoules - currentResidualJoules / secantSlope;
                if (std::isfinite(secantCandidate)) {
                    nextEnergyDeltaJoules = secantCandidate;
                }
            }
        }
        previousEnergyDeltaJoules = trialMantleEnergyDeltaJoules;
        previousResidualJoules = currentResidualJoules;
        mantleEnergyDeltaJoules = nextEnergyDeltaJoules;
    }

    return ReconciledMantleEnergyFixedPoint{
        .mantleEnergyDeltaJoules = mantleEnergyDeltaJoules,
        .lastEvaluatedMantleEnergyJoules = lastEvaluatedMantleEnergyJoules,
        .lastEvaluatedGravitationalPotentialJoules = lastEvaluatedGravitationalPotentialJoules,
    };
}

} // namespace derivean::simulation::planetColumns::detail
