#include "regional-crust-cascade/fn/StepConservativeDryHillslope.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr float maximumRoeringSlopeRatioSquared = 0.84f;
constexpr float maximumStableFaceTransferFraction = 0.18f;
constexpr float dryReposeSlopeFloat = static_cast<float>(dryCoulombReposeSlope);
constexpr float conjugateCosineFloat = static_cast<float>(andersonConjugateCosine);
constexpr float conjugateSineFloat = static_cast<float>(andersonConjugateSine);

[[nodiscard]] inline float evaluateCellCriticalSlope(float competence, float damage, float talusThickness,
                                                     float talusReferenceThickness,
                                                     float intactSlopeHeadroom) noexcept {
    const float clampedCompetence = std::clamp(competence, 0.10f, 1.0f);
    const float clampedDamage = std::clamp(damage, 0.0f, 1.0f);
    // Sharp stratigraphic rock-mechanics competence contrast: intact competent caprock sustains steep 55-72 deg cliff
    // ledges and angular buttresses, while weak strata and heavily jointed conjugate fracture chutes drop toward or
    // slightly below the 34 deg dry granular repose angle to carve recessed stratigraphic benches and talus fans.
    const float intactExcess = std::max(0.0f, clampedCompetence - 0.42f) / 0.58f;
    const float competenceAmplifier = intactExcess * intactExcess * (0.55f + 1.45f * intactExcess);
    const float fracturedBaseSlope =
        dryReposeSlopeFloat * (1.0f - 0.24f * clampedDamage * (1.0f - 0.60f * clampedCompetence));
    const float rockSlope =
        fracturedBaseSlope + intactSlopeHeadroom * competenceAmplifier * (1.0f - 0.86f * clampedDamage);
    const float safeTalus = std::max(talusThickness, 0.0f);
    const float talusFraction = safeTalus / (safeTalus + std::max(talusReferenceThickness, 0.1f));
    return rockSlope + talusFraction * (dryReposeSlopeFloat - rockSlope);
}

// Pollard & Aydin (1988) / Anderson (1951) conjugate joint-plane orientation factor: steep rock walls facing orthogonal
// to conjugate brittle joint planes slide more readily than walls parallel to intact joint pillars, breaking up
// circular crater rims and smooth escarpments into polygonal faceted rock masses.
[[nodiscard]] inline float evaluateJointDirectionalSlopeScale(float faceDirectionU, float faceDirectionV, float axisU,
                                                              float axisV, float anisotropy, float strength) noexcept {
    if (!(strength > 0.0f) || !(anisotropy > 0.0f)) {
        return 1.0f;
    }
    const float strikeU = -axisV;
    const float strikeV = axisU;
    const float conjugatePlusU = conjugateCosineFloat * axisU + conjugateSineFloat * strikeU;
    const float conjugatePlusV = conjugateCosineFloat * axisV + conjugateSineFloat * strikeV;
    const float conjugateMinusU = conjugateCosineFloat * axisU - conjugateSineFloat * strikeU;
    const float conjugateMinusV = conjugateCosineFloat * axisV - conjugateSineFloat * strikeV;
    const float dotPlusNormal = faceDirectionU * (-conjugatePlusV) + faceDirectionV * conjugatePlusU;
    const float dotMinusNormal = faceDirectionU * (-conjugateMinusV) + faceDirectionV * conjugateMinusU;
    const float alignmentSquared = std::max(dotPlusNormal * dotPlusNormal, dotMinusNormal * dotMinusNormal);
    return 1.0f + strength * anisotropy * (0.18f - 0.46f * alignmentSquared);
}

template <typename Body> void runParallelRowBands(std::uint32_t rowCount, core::WorkQueue* workQueue, Body&& body) {
    constexpr std::uint32_t rowsPerBatch = 16U;
    const std::size_t batchCount = (static_cast<std::size_t>(rowCount) + rowsPerBatch - 1U) / rowsPerBatch;
    if (workQueue != nullptr && batchCount > 1U) {
        workQueue->runBatch(batchCount, [&](std::size_t batchIndex) noexcept {
            const std::uint32_t beginRow = static_cast<std::uint32_t>(batchIndex * rowsPerBatch);
            const std::uint32_t endRow = std::min(beginRow + rowsPerBatch, rowCount);
            body(beginRow, endRow);
        });
    } else {
        body(0U, rowCount);
    }
}

} // namespace

void stepConservativeRoeringDryHillslope(
    const ConservativeHillslopeParameters& parameters, std::span<const float> cellSpacingMetersU,
    std::span<const float> cellSpacingMetersV, std::span<const float> cellAreaSquareMeters,
    std::span<const float> rockDamage, std::span<const float> localRockCompetence,
    std::span<const float> principalAxisU, std::span<const float> principalAxisV,
    std::span<const float> principalAnisotropy, std::vector<float>& elevationMetersInOut,
    std::vector<float>& talusThicknessMetersInOut, std::vector<float>& exhumationDepthMetersInOut,
    ConservativeHillslopeScratch& scratch, core::WorkQueue* workQueue) {
    const std::uint32_t side = parameters.sideCells;
    const std::size_t totalCells = static_cast<std::size_t>(side) * side;
    if (side < 3U || elevationMetersInOut.size() != totalCells || talusThicknessMetersInOut.size() != totalCells ||
        exhumationDepthMetersInOut.size() != totalCells) {
        return;
    }

    scratch.faceFluxEastCubicMeters.assign(totalCells, 0.0f);
    scratch.faceFluxSouthCubicMeters.assign(totalCells, 0.0f);
    scratch.nextElevationMeters.resize(totalCells);
    scratch.nextTalusThicknessMeters.resize(totalCells);
    scratch.nextExhumationDepthMeters.resize(totalCells);

    const bool hasJointAxes = parameters.jointAnisotropyStrength > 0.0f && principalAxisU.size() == totalCells &&
                              principalAxisV.size() == totalCells && principalAnisotropy.size() == totalCells;
    const float baseDiffusivity = parameters.baseDiffusivityStepSquareMeters;
    const float talusReference = std::max(parameters.talusReferenceThicknessMeters, 0.1f);
    const float headroom = parameters.intactSlopeHeadroom;
    const float jointStrength = parameters.jointAnisotropyStrength;

    // Pass 1: compute strictly antisymmetric staggered-face Roering (1999) nonlinear rockfall volume fluxes [m^3].
    runParallelRowBands(side, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * side;
            const bool computeSouthRow = (row + 1U) < side;
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t center = rowOffset + column;
                const float centerElevation = elevationMetersInOut[center];
                const float centerDamage = rockDamage[center];
                const float centerTalus = talusThicknessMetersInOut[center];
                const float centerTalusFraction = centerTalus / (centerTalus + talusReference);
                const float centerCriticalSlope = evaluateCellCriticalSlope(localRockCompetence[center], centerDamage,
                                                                            centerTalus, talusReference, headroom);

                const auto computeRoeringFaceFlux = [&](std::size_t neighbor, float faceSpacing, float faceLength,
                                                        float directionU, float directionV) noexcept -> float {
                    const float deltaElevation = elevationMetersInOut[neighbor] - centerElevation;
                    if (deltaElevation == 0.0f) {
                        return 0.0f;
                    }
                    const float slope = deltaElevation / faceSpacing;
                    const float neighborDamage = rockDamage[neighbor];
                    const float neighborTalus = talusThicknessMetersInOut[neighbor];
                    const float neighborTalusFraction = neighborTalus / (neighborTalus + talusReference);
                    const float neighborCriticalSlope = evaluateCellCriticalSlope(
                        localRockCompetence[neighbor], neighborDamage, neighborTalus, talusReference, headroom);
                    float faceCriticalSlope = 0.5f * (centerCriticalSlope + neighborCriticalSlope);
                    if (hasJointAxes) {
                        const float meanAxisU = 0.5f * (principalAxisU[center] + principalAxisU[neighbor]);
                        const float meanAxisV = 0.5f * (principalAxisV[center] + principalAxisV[neighbor]);
                        const float meanAnisotropy =
                            0.5f * (principalAnisotropy[center] + principalAnisotropy[neighbor]);
                        faceCriticalSlope *= evaluateJointDirectionalSlopeScale(
                            directionU, directionV, meanAxisU, meanAxisV, meanAnisotropy, jointStrength);
                    }
                    const float slopeRatioSquared =
                        (slope * slope) / std::max(faceCriticalSlope * faceCriticalSlope, 1.0e-4f);
                    // Smooth C-infinity Roering (1999) critical-slope regularization and harmonic CFL limiter keep the
                    // tangent diffusivity strictly contractive (zero exponential perturbation amplification near S_c).
                    const float normalizedRatio = slopeRatioSquared / maximumRoeringSlopeRatioSquared;
                    const float boundedSlopeRatioSquared =
                        slopeRatioSquared / std::sqrt(1.0f + normalizedRatio * normalizedRatio);
                    const float nonlinearBoost = 1.0f / (1.0f - boundedSlopeRatioSquared);
                    const float mobility = 0.14f + 0.86f * (0.5f * (centerDamage + neighborDamage)) +
                                           0.55f * (0.5f * (centerTalusFraction + neighborTalusFraction));
                    const float rawVolumeFlux = -baseDiffusivity * mobility * nonlinearBoost * slope * faceLength;
                    const float minimumCellArea =
                        std::min(cellAreaSquareMeters[center], cellAreaSquareMeters[neighbor]);
                    const float maximumStableVolume =
                        maximumStableFaceTransferFraction * minimumCellArea * std::abs(deltaElevation);
                    const float fluxRatio = rawVolumeFlux / std::max(maximumStableVolume, 1.0e-6f);
                    return rawVolumeFlux / std::sqrt(1.0f + fluxRatio * fluxRatio);
                };

                if (column + 1U < side) {
                    const std::size_t east = center + 1U;
                    scratch.faceFluxEastCubicMeters[center] = computeRoeringFaceFlux(
                        east, 0.5f * (cellSpacingMetersU[center] + cellSpacingMetersU[east]),
                        0.5f * (cellSpacingMetersV[center] + cellSpacingMetersV[east]), 1.0f, 0.0f);
                }
                if (computeSouthRow) {
                    const std::size_t south = center + side;
                    scratch.faceFluxSouthCubicMeters[center] = computeRoeringFaceFlux(
                        south, 0.5f * (cellSpacingMetersV[center] + cellSpacingMetersV[south]),
                        0.5f * (cellSpacingMetersU[center] + cellSpacingMetersU[south]), 0.0f, 1.0f);
                }
            }
        }
    });

    // Pass 2: exact finite-volume flux divergence update conserving total solid volume across all interior faces.
    const bool closedDomain = parameters.zeroExteriorBoundaryFlux;
    runParallelRowBands(side, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * side;
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t center = rowOffset + column;
                const bool onOuterRim = (row == 0U || row + 1U == side || column == 0U || column + 1U == side);
                if (!closedDomain && onOuterRim) {
                    scratch.nextElevationMeters[center] = elevationMetersInOut[center];
                    scratch.nextTalusThicknessMeters[center] = talusThicknessMetersInOut[center];
                    scratch.nextExhumationDepthMeters[center] = exhumationDepthMetersInOut[center];
                    continue;
                }
                const float fluxWest = column > 0U ? scratch.faceFluxEastCubicMeters[center - 1U] : 0.0f;
                const float fluxEast = (column + 1U < side) ? scratch.faceFluxEastCubicMeters[center] : 0.0f;
                const float fluxNorth = row > 0U ? scratch.faceFluxSouthCubicMeters[center - side] : 0.0f;
                const float fluxSouth = (row + 1U < side) ? scratch.faceFluxSouthCubicMeters[center] : 0.0f;

                const float netVolumeCubicMeters = (fluxWest - fluxEast) + (fluxNorth - fluxSouth);
                const float deltaElevationMeters = netVolumeCubicMeters / std::max(cellAreaSquareMeters[center], 1.0f);
                scratch.nextElevationMeters[center] = elevationMetersInOut[center] + deltaElevationMeters;

                float updatedTalus = talusThicknessMetersInOut[center];
                float updatedExhumation = exhumationDepthMetersInOut[center];
                if (deltaElevationMeters > 0.0f) {
                    updatedTalus += deltaElevationMeters;
                } else if (deltaElevationMeters < 0.0f) {
                    const float erodedMeters = -deltaElevationMeters;
                    const float strippedTalus = std::min(updatedTalus, erodedMeters);
                    updatedTalus -= strippedTalus;
                    updatedExhumation += (erodedMeters - strippedTalus);
                }
                scratch.nextTalusThicknessMeters[center] = updatedTalus;
                scratch.nextExhumationDepthMeters[center] = updatedExhumation;
            }
        }
    });

    elevationMetersInOut.swap(scratch.nextElevationMeters);
    talusThicknessMetersInOut.swap(scratch.nextTalusThicknessMeters);
    exhumationDepthMetersInOut.swap(scratch.nextExhumationDepthMeters);
}

} // namespace derivean::engine::regionalCrustCascade
