#include "column-fracture/fn/RigidPlateMultigridSmoothers.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnFracture::detail {

bool evaluatePrimaryCoarseKrylovStep(std::size_t dimension, const double* primaryDirectionData,
                                     const double* primaryActionData, const double* rightHandSideData,
                                     double* krylovResidualOut, double* solutionOut, double& primaryCurvatureOut,
                                     double& primaryStepOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    auto curvatureVector = highway::Zero(doubleTag);
    auto projectionVector = highway::Zero(doubleTag);
    auto rightNormVector = highway::Zero(doubleTag);
    std::size_t index = 0U;
    for (; index + laneCount <= dimension; index += laneCount) {
        const auto directionValues = highway::LoadU(doubleTag, primaryDirectionData + index);
        const auto actionValues = highway::LoadU(doubleTag, primaryActionData + index);
        const auto rightValues = highway::LoadU(doubleTag, rightHandSideData + index);
        curvatureVector = highway::MulAdd(directionValues, actionValues, curvatureVector);
        projectionVector = highway::MulAdd(directionValues, rightValues, projectionVector);
        rightNormVector = highway::MulAdd(rightValues, rightValues, rightNormVector);
    }
    double primaryCurvature = highway::ReduceSum(doubleTag, curvatureVector);
    double primaryProjection = highway::ReduceSum(doubleTag, projectionVector);
    double rightHandSideNormSquared = highway::ReduceSum(doubleTag, rightNormVector);
    for (; index < dimension; ++index) {
        primaryCurvature += primaryDirectionData[index] * primaryActionData[index];
        primaryProjection += primaryDirectionData[index] * rightHandSideData[index];
        rightHandSideNormSquared += rightHandSideData[index] * rightHandSideData[index];
    }
    if (!(primaryCurvature > 1.0e-60)) {
        std::fill(solutionOut, solutionOut + dimension, 0.0);
        primaryCurvatureOut = 0.0;
        primaryStepOut = 0.0;
        return false;
    }

    const double primaryStep = primaryProjection / primaryCurvature;
    const auto primaryStepVector = highway::Set(doubleTag, primaryStep);
    auto residualNormVector = highway::Zero(doubleTag);
    std::size_t residualIndex = 0U;
    for (; residualIndex + laneCount <= dimension; residualIndex += laneCount) {
        const auto residualValues =
            highway::NegMulAdd(primaryStepVector, highway::LoadU(doubleTag, primaryActionData + residualIndex),
                               highway::LoadU(doubleTag, rightHandSideData + residualIndex));
        highway::StoreU(residualValues, doubleTag, krylovResidualOut + residualIndex);
        residualNormVector = highway::MulAdd(residualValues, residualValues, residualNormVector);
    }
    double residualNormSquared = highway::ReduceSum(doubleTag, residualNormVector);
    for (; residualIndex < dimension; ++residualIndex) {
        const double residualValue = rightHandSideData[residualIndex] - primaryStep * primaryActionData[residualIndex];
        krylovResidualOut[residualIndex] = residualValue;
        residualNormSquared += residualValue * residualValue;
    }
    primaryCurvatureOut = primaryCurvature;
    primaryStepOut = primaryStep;
    if (residualNormSquared <= 0.0625 * rightHandSideNormSquared) {
        std::size_t copyIndex = 0U;
        for (; copyIndex + laneCount <= dimension; copyIndex += laneCount) {
            highway::StoreU(
                highway::Mul(primaryStepVector, highway::LoadU(doubleTag, primaryDirectionData + copyIndex)), doubleTag,
                solutionOut + copyIndex);
        }
        for (; copyIndex < dimension; ++copyIndex) {
            solutionOut[copyIndex] = primaryStep * primaryDirectionData[copyIndex];
        }
        return false;
    }
    return true;
}

void combineSecondaryCoarseKrylovStep(std::size_t dimension, double primaryCurvature, double primaryStep,
                                      const double* primaryDirectionData, const double* primaryActionData,
                                      const double* krylovResidualData, const double* secondaryDirectionData,
                                      const double* secondaryActionData, double* solutionOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    auto couplingVector = highway::Zero(doubleTag);
    auto secondaryCurvatureVector = highway::Zero(doubleTag);
    auto secondaryProjectionVector = highway::Zero(doubleTag);
    std::size_t index = 0U;
    for (; index + laneCount <= dimension; index += laneCount) {
        const auto directionValues = highway::LoadU(doubleTag, secondaryDirectionData + index);
        couplingVector =
            highway::MulAdd(directionValues, highway::LoadU(doubleTag, primaryActionData + index), couplingVector);
        secondaryCurvatureVector = highway::MulAdd(
            directionValues, highway::LoadU(doubleTag, secondaryActionData + index), secondaryCurvatureVector);
        secondaryProjectionVector = highway::MulAdd(
            directionValues, highway::LoadU(doubleTag, krylovResidualData + index), secondaryProjectionVector);
    }
    double couplingCross = highway::ReduceSum(doubleTag, couplingVector);
    double secondaryCurvature = highway::ReduceSum(doubleTag, secondaryCurvatureVector);
    double secondaryProjection = highway::ReduceSum(doubleTag, secondaryProjectionVector);
    for (; index < dimension; ++index) {
        couplingCross += secondaryDirectionData[index] * primaryActionData[index];
        secondaryCurvature += secondaryDirectionData[index] * secondaryActionData[index];
        secondaryProjection += secondaryDirectionData[index] * krylovResidualData[index];
    }

    const double schurCurvature = secondaryCurvature - (couplingCross * couplingCross) / primaryCurvature;
    if (secondaryCurvature > 1.0e-60 && schurCurvature > 1.0e-12 * secondaryCurvature && schurCurvature > 1.0e-60 &&
        std::isfinite(schurCurvature)) {
        const double secondaryWeight = secondaryProjection / schurCurvature;
        const double adjustedPrimaryWeight = primaryStep - (couplingCross / primaryCurvature) * secondaryWeight;
        const auto primaryWeightVector = highway::Set(doubleTag, adjustedPrimaryWeight);
        const auto secondaryWeightVector = highway::Set(doubleTag, secondaryWeight);
        std::size_t combineIndex = 0U;
        for (; combineIndex + laneCount <= dimension; combineIndex += laneCount) {
            const auto combined = highway::MulAdd(
                secondaryWeightVector, highway::LoadU(doubleTag, secondaryDirectionData + combineIndex),
                highway::Mul(primaryWeightVector, highway::LoadU(doubleTag, primaryDirectionData + combineIndex)));
            highway::StoreU(combined, doubleTag, solutionOut + combineIndex);
        }
        for (; combineIndex < dimension; ++combineIndex) {
            solutionOut[combineIndex] = adjustedPrimaryWeight * primaryDirectionData[combineIndex] +
                                        secondaryWeight * secondaryDirectionData[combineIndex];
        }
    } else {
        const auto primaryStepVector = highway::Set(doubleTag, primaryStep);
        std::size_t copyIndex = 0U;
        for (; copyIndex + laneCount <= dimension; copyIndex += laneCount) {
            highway::StoreU(
                highway::Mul(primaryStepVector, highway::LoadU(doubleTag, primaryDirectionData + copyIndex)), doubleTag,
                solutionOut + copyIndex);
        }
        for (; copyIndex < dimension; ++copyIndex) {
            solutionOut[copyIndex] = primaryStep * primaryDirectionData[copyIndex];
        }
    }
}

} // namespace derivean::simulation::columnFracture::detail
