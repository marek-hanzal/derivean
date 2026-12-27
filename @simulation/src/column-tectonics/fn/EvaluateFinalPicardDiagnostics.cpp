#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"

#include "column-tectonics/fn/PlateRheologyMathBatch.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

double evaluateFinalPicardEdgeChunk(std::size_t beginEdge, std::size_t endEdge,
                                    const StaticEdgeShearEntry* edgeShearEntries,
                                    const core::Vector3Double* velocityData,
                                    const CellVelocityGradient2D* velocityGradientData,
                                    const StaticPlateEdgeRheology* staticEdges, const PicardPlateEdgeState* edgeStates,
                                    const double* effectiveYieldPointer, double stabilizationDurationSeconds,
                                    PlateVelocityWorkspace& workspace, double& localMaximumLogChangeOut) noexcept {
    constexpr std::size_t tileCapacity = 64U;
    std::array<double, tileCapacity> logInputs{};
    std::array<double, tileCapacity> logOutputs{};
    std::array<std::size_t, tileCapacity> logEdgeIndices{};

    double localMaximumLogChange = 0.0;
    double localMaximumTensileStress = 0.0;

    for (std::size_t tileBegin = beginEdge; tileBegin < endEdge; tileBegin += tileCapacity) {
        const std::size_t tileEnd = std::min(tileBegin + tileCapacity, endEdge);
        std::size_t logBatchCount = 0U;

        for (std::size_t edgeIndex = tileBegin; edgeIndex < tileEnd; ++edgeIndex) {
            const PlateEdgeKinematics kinematics =
                evaluatePlateEdgeKinematics(edgeShearEntries[edgeIndex], velocityData, velocityGradientData);
            const auto& staticEdge = staticEdges[edgeIndex];
            const auto& edgeState = edgeStates[edgeIndex];
            const double strainRate = kinematics.strainRatePerSecond;

            bool isActivelyYielding = false;
            bool deferredLog = false;
            double targetLogViscosity = staticEdge.logDamagedViscosity;
            if (staticEdge.solidYieldGate > 0.0 && staticEdge.meanBrittleThicknessMeters > 1.0 &&
                strainRate > 1.0e-22) {
                const double damagedTrialStressPascals =
                    staticEdge.damagedViscosityPascalSeconds * staticEdge.twoMeanSolid * strainRate;
                if (damagedTrialStressPascals > staticEdge.yieldStressPascals) {
                    isActivelyYielding = true;
                    const double yieldedViscosity = std::clamp(
                        staticEdge.yieldStressPascals / (staticEdge.twoMeanSolid * strainRate),
                        staticEdge.faultFloorViscosityPascalSeconds, staticEdge.damagedViscosityPascalSeconds);
                    if (yieldedViscosity == staticEdge.faultFloorViscosityPascalSeconds) {
                        targetLogViscosity = staticEdge.solidYieldGate >= 1.0
                                                 ? staticEdge.logFaultFloorViscosity
                                                 : (staticEdge.logDamagedViscosity +
                                                    staticEdge.solidYieldGate * (staticEdge.logFaultFloorViscosity -
                                                                                 staticEdge.logDamagedViscosity));
                    } else {
                        logInputs[logBatchCount] = std::max(yieldedViscosity, 1.0);
                        logEdgeIndices[logBatchCount++] = edgeIndex;
                        deferredLog = true;
                    }
                }
            }
            if (!deferredLog) {
                const double residualLog = targetLogViscosity - edgeState.logEffectiveViscosity;
                if (residualLog != 0.0) {
                    localMaximumLogChange = std::max(localMaximumLogChange, std::abs(residualLog));
                }
            }

            workspace.edgeNormalVelocityMetersPerSecond[edgeIndex] =
                0.5 * (kinematics.velocityFromFirstMetersPerSecond - kinematics.velocityFromSecondMetersPerSecond);
            workspace.edgeConvergenceMetersPerSecond[edgeIndex] = kinematics.edgeConvergenceMetersPerSecond;
            workspace.edgeStrainRatePerSecond[edgeIndex] = strainRate;

            const double currentViscosity = edgeState.effectiveViscosityPascalSeconds;
            const double actualStressPascals = currentViscosity * staticEdge.twoMeanSolid * strainRate;
            double plasticStrainRate = 0.0;
            if (isActivelyYielding) {
                const double currentStabilizationViscosityMeters =
                    computeEdgeGravitationalPotentialEnergyStabilizationViscosityMeters(
                        staticEdge, edgeState, effectiveYieldPointer[edgeIndex], stabilizationDurationSeconds);
                const double stabilizedSheetViscosity =
                    currentViscosity +
                    (staticEdge.fourMeanSolidLithosphere > 4.0e-4
                         ? (currentStabilizationViscosityMeters / staticEdge.fourMeanSolidLithosphere)
                         : 0.0);
                const double stabilizedStressPascals = stabilizedSheetViscosity * staticEdge.twoMeanSolid * strainRate;
                const double onsetRamp = std::clamp((stabilizedStressPascals - 0.85 * staticEdge.yieldStressPascals) /
                                                        std::max(0.15 * staticEdge.yieldStressPascals, 1.0),
                                                    0.0, 1.0);
                const double plasticOnsetWeight = onsetRamp * onsetRamp * (3.0 - 2.0 * onsetRamp);
                if (plasticOnsetWeight > 0.0) {
                    plasticStrainRate = staticEdge.solidYieldGate * plasticOnsetWeight * strainRate *
                                        std::max(0.0, 1.0 - currentViscosity * staticEdge.inverseIntactViscosity);
                }
            }
            workspace.edgePlasticStrainRatePerSecond[edgeIndex] = plasticStrainRate;
            workspace.edgeEffectiveStressPascals[edgeIndex] = actualStressPascals;

            const double edgeDivergence = std::max(0.0, -kinematics.edgeConvergenceMetersPerSecond);
            if (edgeDivergence > 0.0) {
                localMaximumTensileStress = std::max(localMaximumTensileStress, actualStressPascals);
            }
            const double boundaryWeakness = effectiveYieldPointer[edgeIndex];
            if (edgeDivergence > 0.0 && boundaryWeakness > 0.1) {
                const double divergenceRatio =
                    edgeDivergence / (edgeDivergence + activeCollisionVelocityScaleMetersPerSecond);
                workspace.edgeRiftOpeningFactor[edgeIndex] =
                    std::clamp((boundaryWeakness * boundaryWeakness) * divergenceRatio, 0.0, 1.0);
            } else {
                workspace.edgeRiftOpeningFactor[edgeIndex] = 0.0;
            }
        }

        if (logBatchCount > 0U) {
            evaluateNaturalLogBatchHighway(logInputs.data(), logOutputs.data(), logBatchCount);
            for (std::size_t batchIndex = 0U; batchIndex < logBatchCount; ++batchIndex) {
                const std::size_t edgeIndex = logEdgeIndices[batchIndex];
                const auto& staticEdge = staticEdges[edgeIndex];
                const double yieldedLogViscosity = logOutputs[batchIndex];
                const double targetLogViscosity =
                    staticEdge.solidYieldGate >= 1.0
                        ? yieldedLogViscosity
                        : (staticEdge.logDamagedViscosity +
                           staticEdge.solidYieldGate * (yieldedLogViscosity - staticEdge.logDamagedViscosity));
                const double residualLog = targetLogViscosity - edgeStates[edgeIndex].logEffectiveViscosity;
                if (residualLog != 0.0) {
                    localMaximumLogChange = std::max(localMaximumLogChange, std::abs(residualLog));
                }
            }
        }
    }

    localMaximumLogChangeOut = localMaximumLogChange;
    return localMaximumTensileStress;
}

} // namespace derivean::simulation::columnTectonics::detail
