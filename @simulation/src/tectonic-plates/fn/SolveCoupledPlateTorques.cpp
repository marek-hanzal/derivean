#include "tectonic-plates/fn/SolveCoupledPlateTorques.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "tectonic-plates/fn/SymmetricTensor3x3Operations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::tectonicPlates {
namespace {

void addSymmetricTensor3x3(SymmetricTensor3x3& accumulator, const SymmetricTensor3x3& increment) noexcept {
    accumulator.element00 += increment.element00;
    accumulator.element01 += increment.element01;
    accumulator.element02 += increment.element02;
    accumulator.element11 += increment.element11;
    accumulator.element12 += increment.element12;
    accumulator.element22 += increment.element22;
}

[[nodiscard]] bool isFiniteSymmetricTensor3x3(const SymmetricTensor3x3& tensor) noexcept {
    return std::isfinite(tensor.element00) && std::isfinite(tensor.element01) && std::isfinite(tensor.element02) &&
           std::isfinite(tensor.element11) && std::isfinite(tensor.element12) && std::isfinite(tensor.element22);
}

void applyCoupledTorqueOperator(std::span<const SymmetricTensor3x3> plateBasalResistanceTensors,
                                std::span<const PlatePairMarginCoupling> marginCouplings,
                                std::span<const math::Vector3Double> angularVelocities,
                                std::vector<math::Vector3Double>& outputTorques) {
    const std::size_t plateCount = plateBasalResistanceTensors.size();
    outputTorques.resize(plateCount);
    for (std::size_t slot = 0U; slot < plateCount; ++slot) {
        outputTorques[slot] = multiplySymmetricTensor3x3(plateBasalResistanceTensors[slot], angularVelocities[slot]);
    }
    for (const auto& coupling : marginCouplings) {
        const auto relativeAngularVelocity = math::subtractVectors(angularVelocities[coupling.firstPlateSlot],
                                                                   angularVelocities[coupling.secondPlateSlot]);
        const auto resistingTorque = multiplySymmetricTensor3x3(coupling.resistanceTensor, relativeAngularVelocity);
        outputTorques[coupling.firstPlateSlot] =
            math::addVectors(outputTorques[coupling.firstPlateSlot], resistingTorque);
        outputTorques[coupling.secondPlateSlot] =
            math::subtractVectors(outputTorques[coupling.secondPlateSlot], resistingTorque);
    }
}

[[nodiscard]] double computeBlockInnerProduct(std::span<const math::Vector3Double> first,
                                              std::span<const math::Vector3Double> second) noexcept {
    double sum = 0.0;
    for (std::size_t slot = 0U; slot < first.size(); ++slot) {
        sum += math::computeDotProduct(first[slot], second[slot]);
    }
    return sum;
}

} // namespace

bool solveCoupledPlateAngularVelocities(std::span<const SymmetricTensor3x3> plateBasalResistanceTensors,
                                        std::span<const PlatePairMarginCoupling> marginCouplings,
                                        std::span<const math::Vector3Double> plateDrivingTorques,
                                        std::vector<math::Vector3Double>& angularVelocitiesOut) {
    const std::size_t plateCount = plateBasalResistanceTensors.size();
    angularVelocitiesOut.assign(plateCount, math::Vector3Double{0.0, 0.0, 0.0});
    if (plateCount == 0U || plateDrivingTorques.size() != plateCount) {
        return false;
    }

    // Validate all resistance tensors, margin slot bounds, and driving torques before any zero-torque shortcut.
    for (const auto& basalTensor : plateBasalResistanceTensors) {
        if (!isFiniteSymmetricTensor3x3(basalTensor)) {
            return false;
        }
    }
    std::vector<SymmetricTensor3x3> diagonalBlocks(plateBasalResistanceTensors.begin(),
                                                   plateBasalResistanceTensors.end());
    for (const auto& coupling : marginCouplings) {
        if (coupling.firstPlateSlot >= plateCount || coupling.secondPlateSlot >= plateCount ||
            !isFiniteSymmetricTensor3x3(coupling.resistanceTensor)) {
            return false;
        }
        addSymmetricTensor3x3(diagonalBlocks[coupling.firstPlateSlot], coupling.resistanceTensor);
        addSymmetricTensor3x3(diagonalBlocks[coupling.secondPlateSlot], coupling.resistanceTensor);
    }

    double maximumTorqueMagnitude = 0.0;
    for (const auto& torque : plateDrivingTorques) {
        if (!std::isfinite(torque.coordinateX) || !std::isfinite(torque.coordinateY) ||
            !std::isfinite(torque.coordinateZ)) {
            return false;
        }
        maximumTorqueMagnitude = std::max({maximumTorqueMagnitude, std::abs(torque.coordinateX),
                                           std::abs(torque.coordinateY), std::abs(torque.coordinateZ)});
    }
    if (maximumTorqueMagnitude == 0.0) {
        return true;
    }

    // Scale driving torques by 1 / maximumTorqueMagnitude so extreme torque magnitudes (e.g. 1e-200 or 1e200)
    // cannot underflow or overflow inner products during PCG iterations.
    const double inverseTorqueScale = 1.0 / maximumTorqueMagnitude;
    std::vector<math::Vector3Double> scaledTorques(plateCount);
    for (std::size_t slot = 0U; slot < plateCount; ++slot) {
        scaledTorques[slot] = math::scaleVector(plateDrivingTorques[slot], inverseTorqueScale);
    }
    const double rightHandNormSquared = computeBlockInnerProduct(scaledTorques, scaledTorques);
    if (!std::isfinite(rightHandNormSquared) || rightHandNormSquared <= 0.0) {
        return false;
    }

    std::vector<math::Vector3Double> residual = scaledTorques;
    std::vector<math::Vector3Double> preconditionedResidual(plateCount);
    for (std::size_t slot = 0U; slot < plateCount; ++slot) {
        preconditionedResidual[slot] = solveSymmetricPositiveDefinite3x3(diagonalBlocks[slot], residual[slot]);
    }

    std::vector<math::Vector3Double> searchDirection = preconditionedResidual;
    std::vector<math::Vector3Double> operatorTimesDirection(plateCount);
    double residualDotPreconditioned = computeBlockInnerProduct(residual, preconditionedResidual);
    if (!std::isfinite(residualDotPreconditioned)) {
        return false;
    }

    const double residualStopSquared = 1.0e-28 * rightHandNormSquared;
    const std::size_t maximumIterations = 6U * plateCount + 24U;
    for (std::size_t iteration = 0U; iteration < maximumIterations; ++iteration) {
        if (residualDotPreconditioned <= 0.0) {
            break;
        }
        applyCoupledTorqueOperator(plateBasalResistanceTensors, marginCouplings, searchDirection,
                                   operatorTimesDirection);
        const double directionCurvature = computeBlockInnerProduct(searchDirection, operatorTimesDirection);
        if (!std::isfinite(directionCurvature)) {
            return false;
        }
        if (directionCurvature <= 0.0) {
            break;
        }
        const double stepAlpha = residualDotPreconditioned / directionCurvature;
        if (!std::isfinite(stepAlpha)) {
            return false;
        }
        for (std::size_t slot = 0U; slot < plateCount; ++slot) {
            angularVelocitiesOut[slot] =
                math::addVectors(angularVelocitiesOut[slot], math::scaleVector(searchDirection[slot], stepAlpha));
            residual[slot] =
                math::subtractVectors(residual[slot], math::scaleVector(operatorTimesDirection[slot], stepAlpha));
        }

        const double residualNormSquared = computeBlockInnerProduct(residual, residual);
        if (!std::isfinite(residualNormSquared)) {
            return false;
        }
        if (residualNormSquared <= residualStopSquared) {
            break;
        }

        for (std::size_t slot = 0U; slot < plateCount; ++slot) {
            preconditionedResidual[slot] = solveSymmetricPositiveDefinite3x3(diagonalBlocks[slot], residual[slot]);
        }
        const double nextResidualDotPreconditioned = computeBlockInnerProduct(residual, preconditionedResidual);
        if (!std::isfinite(nextResidualDotPreconditioned)) {
            return false;
        }
        const double directionBeta = nextResidualDotPreconditioned / residualDotPreconditioned;
        for (std::size_t slot = 0U; slot < plateCount; ++slot) {
            searchDirection[slot] =
                math::addVectors(preconditionedResidual[slot], math::scaleVector(searchDirection[slot], directionBeta));
        }
        residualDotPreconditioned = nextResidualDotPreconditioned;
    }

    // Independently verify true residual ||T_scaled - A * omega_scaled|| / ||T_scaled|| <= 1e-8 before unscaling.
    applyCoupledTorqueOperator(plateBasalResistanceTensors, marginCouplings, angularVelocitiesOut,
                               operatorTimesDirection);
    double trueResidualNormSquared = 0.0;
    for (std::size_t slot = 0U; slot < plateCount; ++slot) {
        const auto torqueDifference = math::subtractVectors(scaledTorques[slot], operatorTimesDirection[slot]);
        trueResidualNormSquared += math::computeDotProduct(torqueDifference, torqueDifference);
        angularVelocitiesOut[slot] = math::scaleVector(angularVelocitiesOut[slot], maximumTorqueMagnitude);
        const auto& angularVelocity = angularVelocitiesOut[slot];
        if (!std::isfinite(angularVelocity.coordinateX) || !std::isfinite(angularVelocity.coordinateY) ||
            !std::isfinite(angularVelocity.coordinateZ)) {
            return false;
        }
    }
    return std::isfinite(trueResidualNormSquared) && trueResidualNormSquared <= 1.0e-16 * rightHandNormSquared;
}

} // namespace derivean::simulation::tectonicPlates
