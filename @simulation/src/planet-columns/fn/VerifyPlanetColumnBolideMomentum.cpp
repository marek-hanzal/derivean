#include "planet-columns/fn/PlanetColumnBalanceInternal.hpp"

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::planetColumns::detail {

std::expected<BolideStepConservationDeltas, std::string> verifyBolideMassAndMomentumStep(
    const PlanetColumnBalance& beforeBalance, const PlanetColumnBalance& afterBalance, double planetRadiusMeters) {
    const auto& beforeBolide = beforeBalance.bolideLedger;
    const auto& afterBolide = afterBalance.bolideLedger;

    BolideStepConservationDeltas deltas{};
    deltas.incomingMassKilograms = computeCompensatedScalarDelta(
        beforeBolide.incomingMassKilograms, beforeBolide.incomingMassCompensationKilograms,
        afterBolide.incomingMassKilograms, afterBolide.incomingMassCompensationKilograms);
    deltas.coreAccretedMassKilograms = computeCompensatedScalarDelta(
        beforeBolide.coreAccretedMassKilograms, beforeBolide.coreAccretedMassCompensationKilograms,
        afterBolide.coreAccretedMassKilograms, afterBolide.coreAccretedMassCompensationKilograms);
    deltas.ironAccretedMassKilograms = computeCompensatedScalarDelta(
        beforeBolide.ironAccretedMassKilograms, beforeBolide.ironAccretedMassCompensationKilograms,
        afterBolide.ironAccretedMassKilograms, afterBolide.ironAccretedMassCompensationKilograms);
    deltas.silicateAccretedMassKilograms = computeCompensatedScalarDelta(
        beforeBolide.silicateAccretedMassKilograms, beforeBolide.silicateAccretedMassCompensationKilograms,
        afterBolide.silicateAccretedMassKilograms, afterBolide.silicateAccretedMassCompensationKilograms);
    deltas.volatileAccretedMassKilograms = computeCompensatedScalarDelta(
        beforeBolide.volatileAccretedMassKilograms, beforeBolide.volatileAccretedMassCompensationKilograms,
        afterBolide.volatileAccretedMassKilograms, afterBolide.volatileAccretedMassCompensationKilograms);
    deltas.escapedMassKilograms =
        computeCompensatedScalarDelta(beforeBolide.escapedMassKilograms, beforeBolide.escapedMassCompensationKilograms,
                                      afterBolide.escapedMassKilograms, afterBolide.escapedMassCompensationKilograms);
    deltas.atmosphericEscapeMassKilograms = computeCompensatedScalarDelta(
        beforeBolide.atmosphericEscapeMassKilograms, beforeBolide.atmosphericEscapeMassCompensationKilograms,
        afterBolide.atmosphericEscapeMassKilograms, afterBolide.atmosphericEscapeMassCompensationKilograms);
    deltas.escapedLinearMomentumBoundKilogramMetersPerSecond =
        computeCompensatedScalarDelta(beforeBolide.escapedLinearMomentumBoundKilogramMetersPerSecond,
                                      beforeBolide.escapedLinearMomentumBoundCompensationKilogramMetersPerSecond,
                                      afterBolide.escapedLinearMomentumBoundKilogramMetersPerSecond,
                                      afterBolide.escapedLinearMomentumBoundCompensationKilogramMetersPerSecond);
    if (deltas.incomingMassKilograms < -1.0 || deltas.coreAccretedMassKilograms < -1.0 ||
        deltas.ironAccretedMassKilograms < -1.0 || deltas.silicateAccretedMassKilograms < -1.0 ||
        deltas.volatileAccretedMassKilograms < -1.0 || deltas.escapedMassKilograms < -1.0 ||
        deltas.atmosphericEscapeMassKilograms < -1.0 ||
        deltas.escapedLinearMomentumBoundKilogramMetersPerSecond < -1.0) {
        return std::unexpected("Cumulative bolide mass or momentum-bound ledger decreased across a step");
    }

    // Verify complete incoming projectile mass closure (incoming == accretedIron + accretedSilicate + accretedVolatile
    // + escaped) both cumulatively and across this step so clearing escaped mass is immediately rejected.
    const double cumulativeIncomingBolideMass = afterBolide.totalIncomingMassKilograms();
    const double cumulativeAccountedBolideMass =
        afterBolide.totalIronAccretedMassKilograms() + afterBolide.totalSilicateAccretedMassKilograms() +
        afterBolide.totalVolatileAccretedMassKilograms() + afterBolide.totalEscapedMassKilograms();
    const double cumulativeBolideMassScale =
        std::max({cumulativeIncomingBolideMass, cumulativeAccountedBolideMass, 1.0});
    const double cumulativeBolideMassResidual = std::abs(cumulativeIncomingBolideMass - cumulativeAccountedBolideMass);
    const double stepAccountedBolideMass = deltas.ironAccretedMassKilograms + deltas.silicateAccretedMassKilograms +
                                           deltas.volatileAccretedMassKilograms + deltas.escapedMassKilograms;
    const double stepBolideMassResidual = std::abs(deltas.incomingMassKilograms - stepAccountedBolideMass);
    const double stepBolideMassTolerance =
        massConservationRelativeTolerance * std::max({deltas.incomingMassKilograms, stepAccountedBolideMass, 1.0}) +
        1.0e-13 * cumulativeBolideMassScale;
    if (cumulativeBolideMassResidual > massConservationRelativeTolerance * cumulativeBolideMassScale ||
        stepBolideMassResidual > stepBolideMassTolerance) {
        return std::unexpected(std::format(
            "Bolide projectile mass partition violated: step residual {:.6e} kg, cumulative residual {:.6e} kg",
            stepBolideMassResidual, cumulativeBolideMassResidual));
    }

    // Verify complete linear and angular momentum closure (incoming == delivered + escaped) and Cauchy-Schwarz
    // escaping ejecta impulse bound |p_escaped| <= sum(sqrt(2 * m_escaped * E_escaped)) cumulatively and per step.
    const auto cumulativeLinearClosure =
        core::subtractVectors(afterBolide.incomingLinearMomentumKilogramMetersPerSecond,
                              core::addVectors(afterBolide.deliveredLinearMomentumKilogramMetersPerSecond,
                                               afterBolide.escapedLinearMomentumKilogramMetersPerSecond));
    const double cumulativeLinearScale =
        std::max({core::computeVectorLength(afterBolide.incomingLinearMomentumKilogramMetersPerSecond),
                  core::computeVectorLength(afterBolide.deliveredLinearMomentumKilogramMetersPerSecond),
                  core::computeVectorLength(afterBolide.escapedLinearMomentumKilogramMetersPerSecond), 1.0});
    const auto stepIncomingLinear = core::subtractVectors(afterBolide.incomingLinearMomentumKilogramMetersPerSecond,
                                                          beforeBolide.incomingLinearMomentumKilogramMetersPerSecond);
    const auto stepDeliveredLinear = core::subtractVectors(afterBolide.deliveredLinearMomentumKilogramMetersPerSecond,
                                                           beforeBolide.deliveredLinearMomentumKilogramMetersPerSecond);
    const auto stepEscapedLinear = core::subtractVectors(afterBolide.escapedLinearMomentumKilogramMetersPerSecond,
                                                         beforeBolide.escapedLinearMomentumKilogramMetersPerSecond);
    const auto stepLinearClosure =
        core::subtractVectors(stepIncomingLinear, core::addVectors(stepDeliveredLinear, stepEscapedLinear));
    const double stepLinearScale =
        std::max({core::computeVectorLength(stepIncomingLinear), core::computeVectorLength(stepDeliveredLinear),
                  core::computeVectorLength(stepEscapedLinear), 1.0});
    const double cumulativeLinearResidual = core::computeVectorLength(cumulativeLinearClosure);
    const double stepLinearResidual = core::computeVectorLength(stepLinearClosure);
    const double stepLinearTolerance =
        energyConservationRelativeTolerance * stepLinearScale + 1.0e-12 * cumulativeLinearScale;
    const double stepEscapedLinearMagnitude = core::computeVectorLength(stepEscapedLinear);
    const double cumulativeEscapedLinearMagnitude =
        core::computeVectorLength(afterBolide.escapedLinearMomentumKilogramMetersPerSecond);
    deltas.escapedEnergyJoules =
        computeCompensatedScalarDelta(beforeBolide.escapedEnergyJoules, beforeBolide.escapedEnergyCompensationJoules,
                                      afterBolide.escapedEnergyJoules, afterBolide.escapedEnergyCompensationJoules);
    deltas.atmosphericEscapeKineticEnergyJoules = computeCompensatedScalarDelta(
        beforeBolide.atmosphericEscapeKineticEnergyJoules,
        beforeBolide.atmosphericEscapeKineticEnergyCompensationJoules, afterBolide.atmosphericEscapeKineticEnergyJoules,
        afterBolide.atmosphericEscapeKineticEnergyCompensationJoules);
    const double bolideEscapedEnergyForMomentum =
        std::max(0.0, deltas.escapedEnergyJoules + deltas.atmosphericEscapeKineticEnergyJoules);
    const double cumulativeTotalEscapedMassForMomentum =
        afterBolide.totalEscapedMassKilograms() + afterBolide.totalAtmosphericEscapeMassKilograms();
    const double cumulativeTotalEscapedEnergyForMomentum =
        afterBolide.totalEscapedEnergyJoules() + afterBolide.totalAtmosphericEscapeKineticEnergyJoules();
    const double independentCumulativeEscapedMomentumLimit =
        std::sqrt(std::max(0.0, 2.0 * cumulativeTotalEscapedMassForMomentum * cumulativeTotalEscapedEnergyForMomentum));
    const double independentStepEscapedMomentumLimit = std::sqrt(
        std::max(0.0, 2.0 * std::max(0.0, deltas.escapedMassKilograms + deltas.atmosphericEscapeMassKilograms) *
                          bolideEscapedEnergyForMomentum));
    const double cumulativeEscapedMomentumBound = afterBolide.totalEscapedLinearMomentumBoundKilogramMetersPerSecond();
    const double effectiveCumulativeEscapedLimit =
        std::min(cumulativeEscapedMomentumBound, independentCumulativeEscapedMomentumLimit);
    const double effectiveStepEscapedLimit = std::min(
        std::max(0.0, deltas.escapedLinearMomentumBoundKilogramMetersPerSecond), independentStepEscapedMomentumLimit);
    const double cumulativeEscapedAllowance =
        independentCumulativeEscapedMomentumLimit > 0.0 ? (1.0e-12 * cumulativeLinearScale) : 0.0;
    const double beforeEscapedLinearScale =
        std::max(core::computeVectorLength(beforeBolide.escapedLinearMomentumKilogramMetersPerSecond),
                 beforeBolide.totalEscapedLinearMomentumBoundKilogramMetersPerSecond());
    const double stepEscapedAllowance =
        independentStepEscapedMomentumLimit > 0.0 ? (1.0e-12 * beforeEscapedLinearScale) : 0.0;
    if (cumulativeLinearResidual > energyConservationRelativeTolerance * cumulativeLinearScale ||
        stepLinearResidual > stepLinearTolerance ||
        cumulativeEscapedMomentumBound >
            independentCumulativeEscapedMomentumLimit * (1.0 + 1.0e-10) + cumulativeEscapedAllowance ||
        deltas.escapedLinearMomentumBoundKilogramMetersPerSecond >
            independentStepEscapedMomentumLimit * (1.0 + 1.0e-10) + stepEscapedAllowance ||
        cumulativeEscapedLinearMagnitude >
            effectiveCumulativeEscapedLimit * (1.0 + 1.0e-10) + cumulativeEscapedAllowance ||
        stepEscapedLinearMagnitude > effectiveStepEscapedLimit * (1.0 + 1.0e-10) + stepEscapedAllowance) {
        return std::unexpected(std::format(
            "Bolide linear momentum conservation violated: step residual {:.6e}, cumulative residual {:.6e} kg*m/s",
            stepLinearResidual, cumulativeLinearResidual));
    }

    const auto cumulativeAngularClosure =
        core::subtractVectors(afterBolide.incomingAngularMomentumKilogramMetersSquaredPerSecond,
                              core::addVectors(afterBolide.deliveredAngularMomentumKilogramMetersSquaredPerSecond,
                                               afterBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond));
    const double cumulativeAngularScale =
        std::max({core::computeVectorLength(afterBolide.incomingAngularMomentumKilogramMetersSquaredPerSecond),
                  core::computeVectorLength(afterBolide.deliveredAngularMomentumKilogramMetersSquaredPerSecond),
                  core::computeVectorLength(afterBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond), 1.0});
    const auto stepIncomingAngular =
        core::subtractVectors(afterBolide.incomingAngularMomentumKilogramMetersSquaredPerSecond,
                              beforeBolide.incomingAngularMomentumKilogramMetersSquaredPerSecond);
    const auto stepDeliveredAngular =
        core::subtractVectors(afterBolide.deliveredAngularMomentumKilogramMetersSquaredPerSecond,
                              beforeBolide.deliveredAngularMomentumKilogramMetersSquaredPerSecond);
    const auto stepEscapedAngular =
        core::subtractVectors(afterBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond,
                              beforeBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond);
    const auto stepAngularClosure =
        core::subtractVectors(stepIncomingAngular, core::addVectors(stepDeliveredAngular, stepEscapedAngular));
    const double stepAngularScale =
        std::max({core::computeVectorLength(stepIncomingAngular), core::computeVectorLength(stepDeliveredAngular),
                  core::computeVectorLength(stepEscapedAngular), 1.0});
    const double cumulativeAngularResidual = core::computeVectorLength(cumulativeAngularClosure);
    const double stepAngularResidual = core::computeVectorLength(stepAngularClosure);
    const double stepAngularTolerance =
        energyConservationRelativeTolerance * stepAngularScale + 1.0e-12 * cumulativeAngularScale;
    const double cumulativeEscapedAngularMagnitude =
        core::computeVectorLength(afterBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond);
    const double stepEscapedAngularMagnitude = core::computeVectorLength(stepEscapedAngular);
    const double independentCumulativeEscapedAngularLimit =
        planetRadiusMeters * independentCumulativeEscapedMomentumLimit;
    const double independentStepEscapedAngularLimit = planetRadiusMeters * independentStepEscapedMomentumLimit;
    const double cumulativeEscapedAngularAllowance =
        independentCumulativeEscapedAngularLimit > 0.0 ? (1.0e-12 * cumulativeAngularScale) : 0.0;
    const double beforeEscapedAngularScale =
        core::computeVectorLength(beforeBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond);
    const double stepEscapedAngularAllowance =
        independentStepEscapedAngularLimit > 0.0 ? (1.0e-12 * beforeEscapedAngularScale) : 0.0;
    if (cumulativeAngularResidual > energyConservationRelativeTolerance * cumulativeAngularScale ||
        stepAngularResidual > stepAngularTolerance ||
        cumulativeEscapedAngularMagnitude >
            independentCumulativeEscapedAngularLimit * (1.0 + 1.0e-10) + cumulativeEscapedAngularAllowance ||
        stepEscapedAngularMagnitude >
            independentStepEscapedAngularLimit * (1.0 + 1.0e-10) + stepEscapedAngularAllowance) {
        return std::unexpected(std::format(
            "Bolide angular momentum conservation violated: step residual {:.6e}, cumulative residual {:.6e} kg*m^2/s",
            stepAngularResidual, cumulativeAngularResidual));
    }

    return deltas;
}

} // namespace derivean::simulation::planetColumns::detail
