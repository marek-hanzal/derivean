// Portable Google Highway SIMD batch natural logarithm and exponential helpers for visco-plastic plate rheology.
// See docs/credits.md (Google Highway).
#pragma once

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "rheology/constant/RheologyConstants.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/HighwayMathBatch.hpp"

#include <hwy/contrib/math/math-inl.h>
#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnTectonics::detail {

// Evaluates outputs[i] = log(inputs[i]) using Google Highway SIMD (1 ULP accuracy over positive finite doubles).
inline void evaluateNaturalLogBatchHighway(const double* positiveInputs, double* outputs, std::size_t count) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    std::size_t index = 0U;
    for (; index + laneCount <= count; index += laneCount) {
        const auto argument = highway::LoadU(doubleTag, positiveInputs + index);
        highway::StoreU(highway::Log(doubleTag, argument), doubleTag, outputs + index);
    }
    for (; index < count; ++index) {
        outputs[index] = std::log(positiveInputs[index]);
    }
}

[[nodiscard]] inline double computeEdgeAitkenRelaxationWeight(double baseRelaxationWeight, double previousStep,
                                                              double previousResidual,
                                                              double currentResidual) noexcept {
    constexpr double minimumSignFlipSecantWeight = 0.25;
    constexpr double maximumSignFlipSecantWeight = 0.55;
    constexpr double minimumMonotoneAitkenWeight = 0.50;
    constexpr double maximumMonotoneAitkenWeight = 1.65;
    if (!(std::abs(previousStep) > 1.0e-9)) {
        return baseRelaxationWeight;
    }
    const double deltaResidual = currentResidual - previousResidual;
    if (currentResidual * previousResidual < 0.0) {
        return std::clamp(std::abs(previousStep) / (std::abs(deltaResidual) + 1.0e-12), minimumSignFlipSecantWeight,
                          maximumSignFlipSecantWeight);
    }
    if (std::abs(deltaResidual) > 1.0e-6 && deltaResidual * previousStep < 0.0) {
        return std::clamp(-previousStep / deltaResidual, minimumMonotoneAitkenWeight, maximumMonotoneAitkenWeight);
    }
    return baseRelaxationWeight;
}

inline void commitUpdatedEdgeViscosity(const StaticPlateEdgeRheology& staticEdge, PicardPlateEdgeState& edgeState,
                                       double updatedViscosity, double stabilizationDurationSeconds,
                                       double& effectiveYieldOut, double& viscousStiffnessOut) noexcept {
    edgeState.effectiveViscosityPascalSeconds = updatedViscosity;
    const double yieldedRatio = 1.0 - updatedViscosity * staticEdge.inverseIntactViscosity;
    const double effectiveYield =
        std::clamp(std::max(staticEdge.seedDamage, yieldedRatio), 0.0, columnFracture::maximumDamageValue);
    effectiveYieldOut = effectiveYield;
    viscousStiffnessOut =
        computeEdgeViscousStiffness(staticEdge, edgeState, effectiveYield, stabilizationDurationSeconds);
}

struct StabilizationWeightUpdateResult {
    bool weightsAdjusted = false;
    bool significantStiffnessShift = false;
};

[[nodiscard]] inline StabilizationWeightUpdateResult updateEdgeStabilizationWeights(
    const StaticPlateEdgeRheology& staticEdge, PicardPlateEdgeState& edgeState, double effectiveYieldFraction,
    double stabilizationDurationSeconds, double edgeConvergenceMetersPerSecond, double normalStrainRatePerSecond,
    double strainRatePerSecond, double stabilizationRelaxation, bool freezeStabilizationWeights) noexcept {
    if (freezeStabilizationWeights || !(stabilizationDurationSeconds > 0.0)) {
        return {};
    }
    const double normalStrainFraction =
        (strainRatePerSecond > 1.0e-30) ? std::clamp(normalStrainRatePerSecond / strainRatePerSecond, 0.0, 1.0) : 1.0;
    const double targetNormalStrainWeight = normalStrainFraction * normalStrainFraction;
    const double positiveConvergence = std::max(0.0, edgeConvergenceMetersPerSecond);
    const double targetTrenchFactor =
        staticEdge.subductionTrenchContrast *
        (positiveConvergence / (positiveConvergence + activeCollisionVelocityScaleMetersPerSecond));
    const double targetConvergentThickeningWeight =
        computeTargetConvergentThickeningWeight(edgeConvergenceMetersPerSecond);
    const double previousNormalStrainWeight = edgeState.normalStrainWeight;
    const double previousTrenchFactor = edgeState.convergentTrenchFactor;
    const double previousConvergentThickeningWeight = edgeState.convergentThickeningWeight;
    const double previousStabilizationViscosityMeters =
        computeEdgeGravitationalPotentialEnergyStabilizationViscosityMeters(
            staticEdge, edgeState, effectiveYieldFraction, stabilizationDurationSeconds);
    edgeState.normalStrainWeight =
        previousNormalStrainWeight + stabilizationRelaxation * (targetNormalStrainWeight - previousNormalStrainWeight);
    edgeState.convergentTrenchFactor =
        previousTrenchFactor + stabilizationRelaxation * (targetTrenchFactor - previousTrenchFactor);
    edgeState.convergentThickeningWeight =
        previousConvergentThickeningWeight +
        stabilizationRelaxation * (targetConvergentThickeningWeight - previousConvergentThickeningWeight);
    const bool weightsAdjusted =
        (std::abs(edgeState.normalStrainWeight - previousNormalStrainWeight) > 1.0e-3) ||
        (std::abs(edgeState.convergentTrenchFactor - previousTrenchFactor) > 1.0e-3) ||
        (std::abs(edgeState.convergentThickeningWeight - previousConvergentThickeningWeight) > 1.0e-3);
    if (!weightsAdjusted) {
        return {};
    }
    const double updatedStabilizationViscosityMeters =
        computeEdgeGravitationalPotentialEnergyStabilizationViscosityMeters(
            staticEdge, edgeState, effectiveYieldFraction, stabilizationDurationSeconds);
    const double viscousTerm = staticEdge.fourMeanSolidLithosphere * edgeState.effectiveViscosityPascalSeconds;
    const bool stabilizationNontrivial =
        std::max(previousStabilizationViscosityMeters, updatedStabilizationViscosityMeters) > 0.01 * viscousTerm;
    const bool significantStiffnessShift =
        stabilizationNontrivial &&
        (std::abs(updatedStabilizationViscosityMeters - previousStabilizationViscosityMeters) >
         1.0e-2 * (viscousTerm + updatedStabilizationViscosityMeters));
    return StabilizationWeightUpdateResult{
        .weightsAdjusted = true,
        .significantStiffnessShift = significantStiffnessShift,
    };
}

// Evaluates exact asthenosphere basal drag prefactor (eta_asth / H_asth) for a tile of mantle temperatures using one
// Highway SIMD exponential via eta_ref^(1/3) * clamp(eta_ref * exp(x), eta_min, eta_max)^(2/3) == eta_ref * exp(2x/3).
inline void evaluateAsthenosphereDragRateBatchHighway(const double* mantleTemperaturesKelvin, double* dragRatesOut,
                                                      double* exponentScratch, std::size_t count) noexcept {
    constexpr double activationOverGasConstant =
        thermodynamics::forsteriteEquationOfState.solidActivationEnergyJoulesPerMole /
        material::universalGasConstantJoulesPerMoleKelvin;
    constexpr double inverseReferenceTemperature =
        1.0 / thermodynamics::forsteriteEquationOfState.solidReferenceTemperatureKelvin;
    constexpr double referenceUpperMantleViscosity =
        columnMantle::upperMantleToBulkReferenceViscosityRatio *
        thermodynamics::forsteriteEquationOfState.solidReferenceViscosityPascalSeconds;
    const double minimumUpperExponent =
        std::max(rheology::minimumSolidArrheniusExponent,
                 std::log(columnMantle::minimumConvectingMantleViscosityPascalSeconds / referenceUpperMantleViscosity));
    const double maximumUpperExponent =
        std::min(rheology::maximumSolidArrheniusExponent,
                 std::log(columnMantle::maximumConvectingMantleViscosityPascalSeconds / referenceUpperMantleViscosity));
    constexpr double dragPrefactor = (columnMantle::asthenosphereViscosityRatio * referenceUpperMantleViscosity) /
                                     columnMantle::asthenosphereChannelThicknessMeters;
    for (std::size_t index = 0U; index < count; ++index) {
        const double clampedTemperature = std::max(mantleTemperaturesKelvin[index], 600.0);
        const double rawExponent =
            activationOverGasConstant * ((1.0 / clampedTemperature) - inverseReferenceTemperature);
        exponentScratch[index] = (2.0 / 3.0) * std::clamp(rawExponent, minimumUpperExponent, maximumUpperExponent);
    }
    thermodynamics::evaluateExponentialBatchHighway(exponentScratch, dragRatesOut, count);
    for (std::size_t index = 0U; index < count; ++index) {
        dragRatesOut[index] *= dragPrefactor;
    }
}

} // namespace derivean::simulation::columnTectonics::detail
