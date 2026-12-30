// Cohesive Google Highway SIMD batch log/exp and visco-plastic plate edge rheology helpers (295 lines; see
// docs/credits.md).
#pragma once

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "math/fn/Smoothstep.hpp"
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

// Partitions inelastic damage-producing strain rate continuously into:
//   (1) newly yielded visco-plastic strain rate eps_dot * max(0, 1 - eta_eff / eta_damaged) above sigma_y(D) (zero
//       below yield and continuous at yield onset, free of Kaus stabilization stress), plus
//   (2) dislocation-creep mylonite shear-zone maintenance eps_dot * max(0, eta_eff / eta_damaged - eta_eff /
//   eta_intact)
//       strictly inside already-localized plate boundaries (D > 0.55) actively slipping at >= 1.5-3.5 cm/yr (Bercovici
//       & Ricard 2012, 2014), keeping diffuse intraplate interiors at exact 0.0 while preventing Reuss fault-floor
//       subduction trenches from starving once shear-zone stress drops below brittle yield.
[[nodiscard]] inline double computeEdgeDamageGeneratingStrainRatePerSecond(
    const StaticPlateEdgeRheology& staticEdge, double currentViscosityPascalSeconds, double actualStressPascals,
    double strainRatePerSecond, double inverseCenterDistanceMeters, bool isActivelyYielding) noexcept {
    if (!(staticEdge.solidYieldGate > 0.0) || !(staticEdge.meanBrittleThicknessMeters > 1.0) ||
        !(strainRatePerSecond > 1.0e-22)) {
        return 0.0;
    }
    double activeYieldContribution = 0.0;
    if (isActivelyYielding) {
        const double onsetRamp = std::clamp((actualStressPascals - 0.85 * staticEdge.yieldStressPascals) /
                                                std::max(0.15 * staticEdge.yieldStressPascals, 1.0),
                                            0.0, 1.0);
        const double plasticOnsetWeight = onsetRamp * onsetRamp * (3.0 - 2.0 * onsetRamp);
        activeYieldContribution = plasticOnsetWeight * std::max(0.0, 1.0 - currentViscosityPascalSeconds *
                                                                               staticEdge.inverseDamagedViscosity);
    }
    double myloniteMaintenanceContribution = 0.0;
    if (staticEdge.seedDamage > myloniteLocalizationDamageOnset && inverseCenterDistanceMeters > 1.0e-12) {
        const double preDamagedSlipFraction =
            std::max(0.0, currentViscosityPascalSeconds *
                              (staticEdge.inverseDamagedViscosity - staticEdge.inverseIntactViscosity));
        if (preDamagedSlipFraction > 0.0) {
            const double localizedSlipSpeedMetersPerSecond =
                (strainRatePerSecond * preDamagedSlipFraction) / inverseCenterDistanceMeters;
            if (localizedSlipSpeedMetersPerSecond > myloniteSustainingSlipOnsetMetersPerSecond) {
                const double localizationGate = math::evaluateSmoothStep(
                    myloniteLocalizationDamageOnset, myloniteLocalizationDamageFull, staticEdge.seedDamage);
                const double slipGate = math::evaluateSmoothStep(myloniteSustainingSlipOnsetMetersPerSecond,
                                                                 myloniteSustainingSlipFullMetersPerSecond,
                                                                 localizedSlipSpeedMetersPerSecond);
                myloniteMaintenanceContribution = localizationGate * slipGate * preDamagedSlipFraction;
            }
        }
    }
    return staticEdge.solidYieldGate * strainRatePerSecond *
           std::min(1.0, activeYieldContribution + myloniteMaintenanceContribution);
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

struct PicardEdgeTileEntry {
    double edgeConvergenceMetersPerSecond = 0.0;
    double normalStrainRatePerSecond = 0.0;
    double strainRatePerSecond = 0.0;
    double targetLogViscosity = 0.0;
    double directTargetViscosity = 0.0;
    bool hasDirectTargetViscosity = true;
    std::uint8_t logBatchSlot = 0xFFU;
};

[[nodiscard]] inline PicardEdgeTileEntry evaluateEdgeTargetTileEntry(const PlateEdgeKinematics& kinematics,
                                                                     const StaticPlateEdgeRheology& staticEdge,
                                                                     double* logInputs,
                                                                     std::size_t& logBatchCountInOut) noexcept {
    PicardEdgeTileEntry entry{
        .edgeConvergenceMetersPerSecond = kinematics.edgeConvergenceMetersPerSecond,
        .normalStrainRatePerSecond = kinematics.normalStrainRatePerSecond,
        .strainRatePerSecond = kinematics.strainRatePerSecond,
        .targetLogViscosity = staticEdge.logDamagedViscosity,
        .directTargetViscosity = staticEdge.damagedViscosityPascalSeconds,
        .hasDirectTargetViscosity = true,
        .logBatchSlot = 0xFFU,
    };
    if (staticEdge.solidYieldGate > 0.0 && staticEdge.meanBrittleThicknessMeters > 1.0 &&
        kinematics.strainRatePerSecond > 1.0e-22) {
        const double damagedTrialStressPascals =
            staticEdge.damagedViscosityPascalSeconds * staticEdge.twoMeanSolid * kinematics.strainRatePerSecond;
        if (damagedTrialStressPascals > staticEdge.yieldStressPascals) {
            const double yieldedViscosity =
                std::clamp(staticEdge.yieldStressPascals / (staticEdge.twoMeanSolid * kinematics.strainRatePerSecond),
                           staticEdge.faultFloorViscosityPascalSeconds, staticEdge.damagedViscosityPascalSeconds);
            entry.directTargetViscosity = yieldedViscosity;
            entry.hasDirectTargetViscosity = (staticEdge.solidYieldGate >= 1.0);
            if (yieldedViscosity == staticEdge.faultFloorViscosityPascalSeconds) {
                entry.targetLogViscosity = entry.hasDirectTargetViscosity
                                               ? staticEdge.logFaultFloorViscosity
                                               : (staticEdge.logDamagedViscosity +
                                                  staticEdge.solidYieldGate * (staticEdge.logFaultFloorViscosity -
                                                                               staticEdge.logDamagedViscosity));
            } else {
                entry.logBatchSlot = static_cast<std::uint8_t>(logBatchCountInOut);
                logInputs[logBatchCountInOut++] = std::max(yieldedViscosity, 1.0);
            }
        }
    }
    return entry;
}

inline void commitEdgeNextLogViscosity(std::size_t edgeIndex, double currentLogViscosity, double targetLogViscosity,
                                       double nextLogViscosity, double directTargetViscosity,
                                       bool allowDirectTargetFastPath, bool stabilizationWeightsAdjusted,
                                       double stabilizationDurationSeconds, const StaticPlateEdgeRheology& staticEdge,
                                       PicardPlateEdgeState& edgeState, double* effectiveYieldPointer,
                                       double* viscousStiffnessPointer, double* exponentialInputs,
                                       std::size_t* exponentialEdgeIndices, std::size_t& exponentialBatchCountInOut,
                                       std::uint32_t& localShiftedEdgeCountInOut,
                                       std::uint32_t& localTopologyShiftedEdgeCountInOut,
                                       std::uint32_t& localTopologyRupturedEdgeCountInOut) noexcept {
    if (nextLogViscosity != currentLogViscosity) {
        edgeState.logEffectiveViscosity = nextLogViscosity;
        if (nextLogViscosity == staticEdge.logDamagedViscosity ||
            nextLogViscosity == staticEdge.logFaultFloorViscosity ||
            (allowDirectTargetFastPath && nextLogViscosity == targetLogViscosity)) {
            const double directViscosity = (nextLogViscosity == staticEdge.logDamagedViscosity)
                                               ? staticEdge.damagedViscosityPascalSeconds
                                               : ((nextLogViscosity == staticEdge.logFaultFloorViscosity)
                                                      ? staticEdge.faultFloorViscosityPascalSeconds
                                                      : directTargetViscosity);
            commitUpdatedEdgeViscosity(staticEdge, edgeState, directViscosity, stabilizationDurationSeconds,
                                       effectiveYieldPointer[edgeIndex], viscousStiffnessPointer[edgeIndex]);
        } else {
            exponentialInputs[exponentialBatchCountInOut] = nextLogViscosity;
            exponentialEdgeIndices[exponentialBatchCountInOut++] = edgeIndex;
        }
    } else if (stabilizationWeightsAdjusted) {
        viscousStiffnessPointer[edgeIndex] = computeEdgeViscousStiffness(
            staticEdge, edgeState, effectiveYieldPointer[edgeIndex], stabilizationDurationSeconds);
    }
    if (std::abs(nextLogViscosity - edgeState.logViscosityAtLastPreconditionerBuild) > 0.75) {
        ++localShiftedEdgeCountInOut;
    }
    const double topologyLogDifference = std::abs(nextLogViscosity - edgeState.logViscosityAtLastTopologyBuild);
    if (topologyLogDifference > 0.75) {
        ++localTopologyShiftedEdgeCountInOut;
        if (topologyLogDifference > 2.3) {
            ++localTopologyRupturedEdgeCountInOut;
        }
    }
}

inline void flushExponentialViscosityTile(std::size_t exponentialBatchCount, const double* exponentialInputs,
                                          double* exponentialOutputs, const std::size_t* exponentialEdgeIndices,
                                          const StaticPlateEdgeRheology* staticEdges, PicardPlateEdgeState* edgeStates,
                                          double stabilizationDurationSeconds, double* effectiveYieldPointer,
                                          double* viscousStiffnessPointer) noexcept {
    if (exponentialBatchCount == 0U) {
        return;
    }
    thermodynamics::evaluateExponentialBatchHighway(exponentialInputs, exponentialOutputs, exponentialBatchCount);
    for (std::size_t batchIndex = 0U; batchIndex < exponentialBatchCount; ++batchIndex) {
        const std::size_t edgeIndex = exponentialEdgeIndices[batchIndex];
        const auto& staticEdge = staticEdges[edgeIndex];
        const double updatedViscosity =
            std::clamp(exponentialOutputs[batchIndex], staticEdge.faultFloorViscosityPascalSeconds,
                       staticEdge.damagedViscosityPascalSeconds);
        commitUpdatedEdgeViscosity(staticEdge, edgeStates[edgeIndex], updatedViscosity, stabilizationDurationSeconds,
                                   effectiveYieldPointer[edgeIndex], viscousStiffnessPointer[edgeIndex]);
    }
}

} // namespace derivean::simulation::columnTectonics::detail
