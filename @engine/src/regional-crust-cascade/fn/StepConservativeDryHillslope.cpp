// Cohesive single-owner two-layer finite-volume dry hillslope solver (348 lines): combines Culmann (1866) / Hoek &
// Brown (1997) / Schmidt & Montgomery (1995) cohesive cliff failure (intact -> granular) with strictly antisymmetric
// Roering (1999) cohesionless granular transport while never diffusing intact cohesive bedrock.
#include "regional-crust-cascade/fn/StepConservativeDryHillslope.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/RegionalTileSolverHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr float maximumRoeringSlopeRatioSquared = 0.84f;
constexpr float inverseMaximumRoeringSlopeRatioSquared = 1.0f / maximumRoeringSlopeRatioSquared;
constexpr float maximumStableFaceTransferFraction = 0.18f;
constexpr float maximumDonorGranularFaceFraction = 0.22f;
constexpr float maximumSpallFractionPerStep = 0.14f;
constexpr float dryReposeSlopeFloat = static_cast<float>(dryCoulombReposeSlope);
constexpr float inverseDryReposeSlopeSquared = 1.0f / (dryReposeSlopeFloat * dryReposeSlopeFloat);
constexpr float intactFrictionSlopeFloat = static_cast<float>(intactBedrockFrictionSlope);
constexpr float intactFrictionCosineFloat = 0.8191520442889918f; // cos(35 deg)
constexpr float intactFrictionSineFloat = 0.5735764363510460f;   // sin(35 deg)
constexpr float conjugateCosineFloat = static_cast<float>(andersonConjugateCosine);
constexpr float conjugateSineFloat = static_cast<float>(andersonConjugateSine);

// Pollard & Aydin (1988) / Anderson (1951) conjugate joint-plane orientation factor: steep rock faces oriented across
// conjugate brittle joint planes have lower effective rock-mass cohesion than intact buttresses parallel to joint ribs.
[[nodiscard]] inline float evaluateJointCohesionScale(float faceDirectionU, float faceDirectionV, float axisU,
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
    return std::clamp(1.0f + strength * anisotropy * (0.18f - 0.48f * alignmentSquared), 0.45f, 1.35f);
}

// Culmann (1866) / Hoek & Brown (1997) / Schmidt & Montgomery (1995) critical intact cliff height H_c(beta):
// H_c(beta) = (4 * c_eff / (rho * g)) * sin(beta) * cos(phi) / (1 - cos(beta - phi)).
// For vertical cliffs (beta = 90 deg), reduces identically to (4 * c_eff / (rho * g)) * tan(pi/4 + phi/2).
// Slopes gentler than internal friction angle phi (35 deg) are unconditionally stable (returns 0 excess).
[[nodiscard]] inline float evaluateCulmannUnstableExcessMeters(float heightDropMeters, float horizontalSpacingMeters,
                                                               float effectiveCohesionPascals,
                                                               float unitWeightNewtonsPerCubicMeter) noexcept {
    if (!(heightDropMeters > 0.0f) || !(horizontalSpacingMeters > 0.0f) || !(unitWeightNewtonsPerCubicMeter > 0.0f)) {
        return 0.0f;
    }
    const float slope = heightDropMeters / horizontalSpacingMeters;
    if (!(slope > intactFrictionSlopeFloat)) {
        return 0.0f;
    }
    const float inverseHypotenuse = 1.0f / std::sqrt(1.0f + slope * slope);
    const float cosineBeta = inverseHypotenuse;
    const float sineBeta = slope * inverseHypotenuse;
    const float cosineDifference = cosineBeta * intactFrictionCosineFloat + sineBeta * intactFrictionSineFloat;
    const float denominator = std::max(1.0f - cosineDifference, 1.0e-5f);
    const float criticalHeightMeters =
        ((4.0f * std::max(effectiveCohesionPascals, 0.0f)) / unitWeightNewtonsPerCubicMeter) *
        ((sineBeta * intactFrictionCosineFloat) / denominator);
    const float rawExcess = heightDropMeters - criticalHeightMeters;
    if (!(rawExcess > 0.0f)) {
        return 0.0f;
    }
    // Smooth C^1 transition at H_c preventing threshold chatter under millimeter elevation perturbations.
    const float smoothScale = std::max(0.05f * criticalHeightMeters, 0.5f);
    return (rawExcess * rawExcess) / (rawExcess + smoothScale);
}

} // namespace

void stepConservativeRoeringDryHillslope(
    const ConservativeHillslopeParameters& parameters, std::span<const float> cellSpacingMetersU,
    std::span<const float> cellSpacingMetersV, std::span<const float> cellAreaSquareMeters,
    std::span<const float> rockDamage, std::span<const float> localRockCompetence,
    std::span<const float> principalAxisU, std::span<const float> principalAxisV,
    std::span<const float> principalAnisotropy, std::vector<float>& intactElevationMetersInOut,
    std::vector<float>& granularThicknessMetersInOut, std::vector<float>& elevationMetersInOut,
    std::vector<float>& exhumationDepthMetersInOut, ConservativeHillslopeScratch& scratch, core::WorkQueue* workQueue,
    std::span<const float> cellCohesionPascals, std::span<const float> impactBrecciaDamage) {
    const std::uint32_t side = parameters.sideCells;
    const std::size_t totalCells = static_cast<std::size_t>(side) * side;
    if (side < 3U || intactElevationMetersInOut.size() != totalCells ||
        granularThicknessMetersInOut.size() != totalCells || elevationMetersInOut.size() != totalCells ||
        exhumationDepthMetersInOut.size() != totalCells) {
        return;
    }

    scratch.faceFluxEastCubicMeters.resize(totalCells);
    scratch.faceFluxSouthCubicMeters.resize(totalCells);
    scratch.spallMeters.resize(totalCells);
    scratch.nextIntactElevationMeters.resize(totalCells);
    scratch.nextGranularThicknessMeters.resize(totalCells);
    scratch.nextElevationMeters.resize(totalCells);
    scratch.nextExhumationDepthMeters.resize(totalCells);

    const bool hasJointAxes = parameters.jointAnisotropyStrength > 0.0f && principalAxisU.size() == totalCells &&
                              principalAxisV.size() == totalCells && principalAnisotropy.size() == totalCells;
    const bool hasImpactBreccia = impactBrecciaDamage.size() == totalCells;
    const float baseDiffusivity = parameters.baseDiffusivityStepSquareMeters;
    const float granularReference = std::max(parameters.granularReferenceThicknessMeters, 0.1f);
    const float jointStrength = parameters.jointAnisotropyStrength;
    const float unitWeight = std::max(parameters.rockDensityKilogramsPerCubicMeter, 100.0f) *
                             std::max(parameters.gravityMetersPerSecondSquared, 0.1f);
    const bool hasPerCellCohesion = cellCohesionPascals.size() == totalCells;
    const float baseRockMassCohesionPascals = std::max(parameters.referenceLaboratoryCohesionPascals, 1.0e5f) *
                                              static_cast<float>(intactBedrockRockMassCohesionScale);
    const bool closedDomain = parameters.zeroExteriorBoundaryFlux;
    constexpr float steepPrecheckSlopeThreshold = 0.999f * intactFrictionSlopeFloat;
    const float* const impactBrecciaData = hasImpactBreccia ? impactBrecciaDamage.data() : nullptr;

    const float* const spacingUData = cellSpacingMetersU.data();
    const float* const spacingVData = cellSpacingMetersV.data();
    const float* const cellAreaData = cellAreaSquareMeters.data();
    const float* const intactData = intactElevationMetersInOut.data();
    const float* const granularData = granularThicknessMetersInOut.data();
    const float* const elevationData = elevationMetersInOut.data();
    float* const faceFluxEastData = scratch.faceFluxEastCubicMeters.data();
    float* const faceFluxSouthData = scratch.faceFluxSouthCubicMeters.data();
    float* const spallData = scratch.spallMeters.data();

    // Pass 1 (strictly synchronous radius-1 read of step n):
    // A) Culmann / Hoek-Brown cohesive bedrock failure spall from intactElevationMeters -> granularThicknessMeters.
    // B) Strictly antisymmetric staggered-face Roering (1999) nonlinear transport of ONLY granularThicknessMeters.
    runRegionalTileRowBatches(side, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * side;
            const bool computeSouthRow = (row + 1U) < side;
            const bool onRowRim = (row == 0U || !computeSouthRow);
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t center = rowOffset + column;
                const float centerElevation = elevationData[center];
                const float centerIntact = intactData[center];
                const float centerGranular = std::max(granularData[center], 0.0f);
                const float centerSpacingU = spacingUData[center];
                const float centerSpacingV = spacingVData[center];

                // A) Cohesive cliff stability check against 4 neighbors (never diffuses gentle or sub-H_c bedrock!).
                // Fast pre-check against internal friction slope (~35 deg) skips >95% of cells before cohesion math.
                float spalledMeters = 0.0f;
                const bool onOuterRim = onRowRim || column == 0U || (column + 1U == side);
                if (closedDomain || !onOuterRim) {
                    const float westSpacing = column > 0U ? 0.5f * (centerSpacingU + spacingUData[center - 1U]) : 0.0f;
                    const float eastSpacing =
                        (column + 1U < side) ? 0.5f * (centerSpacingU + spacingUData[center + 1U]) : 0.0f;
                    const float northSpacing = row > 0U ? 0.5f * (centerSpacingV + spacingVData[center - side]) : 0.0f;
                    const float southSpacing =
                        computeSouthRow ? 0.5f * (centerSpacingV + spacingVData[center + side]) : 0.0f;

                    const float westDrop = column > 0U ? (centerIntact - elevationData[center - 1U]) : 0.0f;
                    const float eastDrop = (column + 1U < side) ? (centerIntact - elevationData[center + 1U]) : 0.0f;
                    const float northDrop = row > 0U ? (centerIntact - elevationData[center - side]) : 0.0f;
                    const float southDrop = computeSouthRow ? (centerIntact - elevationData[center + side]) : 0.0f;

                    const bool westSteep = westDrop > steepPrecheckSlopeThreshold * westSpacing;
                    const bool eastSteep = eastDrop > steepPrecheckSlopeThreshold * eastSpacing;
                    const bool northSteep = northDrop > steepPrecheckSlopeThreshold * northSpacing;
                    const bool southSteep = southDrop > steepPrecheckSlopeThreshold * southSpacing;
                    if (westSteep || eastSteep || northSteep || southSteep) {
                        const float centerCompetence = std::clamp(localRockCompetence[center], 0.10f, 1.0f);
                        const float tectonicDamage = std::clamp(rockDamage[center], 0.0f, 1.0f);
                        const float brecciaDamage =
                            hasImpactBreccia ? std::clamp(impactBrecciaData[center], 0.0f, 1.0f) : 0.0f;
                        const float centerDamage =
                            std::clamp(tectonicDamage + (1.0f - tectonicDamage) * brecciaDamage, 0.0f, 1.0f);
                        const float cellRockMassCohesion =
                            hasPerCellCohesion ? (std::max(cellCohesionPascals[center], 1.0e5f) *
                                                  static_cast<float>(intactBedrockRockMassCohesionScale))
                                               : baseRockMassCohesionPascals;
                        const float competenceStrength = 0.20f + 0.80f * centerCompetence * centerCompetence;
                        const float effectiveCohesion =
                            cellRockMassCohesion * competenceStrength * (1.0f - 0.85f * centerDamage);
                        float maximumUnstableExcess = 0.0f;
                        // Trace contiguous steep scarp face downslope to measure physical cliff height H rather than
                        // grid-dependent 1-cell dz (Culmann 1866; Schmidt & Montgomery 1995).
                        const auto evaluateCardinalScarpExcess = [&](int stepColumn, int stepRow, float directionU,
                                                                     float directionV) noexcept {
                            float faceCohesion = effectiveCohesion;
                            if (hasJointAxes) {
                                faceCohesion *= evaluateJointCohesionScale(
                                    directionU, directionV, principalAxisU[center], principalAxisV[center],
                                    principalAnisotropy[center], jointStrength);
                            }
                            const float localAxisSpacing =
                                stepColumn != 0 ? std::max(centerSpacingU, 0.5f) : std::max(centerSpacingV, 0.5f);
                            const std::uint32_t maxWalkSteps =
                                parameters.maximumCulmannScarpWalkCells > 0U
                                    ? parameters.maximumCulmannScarpWalkCells
                                    : std::clamp(static_cast<std::uint32_t>(std::lround(36.0f / localAxisSpacing)), 1U,
                                                 16U);
                            const float* const axisSpacingData = stepColumn != 0 ? spacingUData : spacingVData;
                            std::size_t currentIndex = center;
                            int currentColumn = static_cast<int>(column);
                            int currentRow = static_cast<int>(row);
                            float cumulativeRunMeters = 0.0f;
                            for (std::uint32_t walkStep = 0U; walkStep < maxWalkSteps; ++walkStep) {
                                const int nextColumn = currentColumn + stepColumn;
                                const int nextRow = currentRow + stepRow;
                                if (nextColumn < 0 || nextColumn >= static_cast<int>(side) || nextRow < 0 ||
                                    nextRow >= static_cast<int>(side)) {
                                    break;
                                }
                                const std::size_t nextIndex =
                                    static_cast<std::size_t>(nextRow) * side + static_cast<std::size_t>(nextColumn);
                                const float stepSpacing =
                                    0.5f * (axisSpacingData[currentIndex] + axisSpacingData[nextIndex]);
                                const float stepDrop = (walkStep == 0U ? centerIntact : elevationData[currentIndex]) -
                                                       elevationData[nextIndex];
                                if (!(stepDrop > steepPrecheckSlopeThreshold * stepSpacing)) {
                                    break;
                                }
                                cumulativeRunMeters += stepSpacing;
                                const float totalScarpDropMeters = centerIntact - elevationData[nextIndex];
                                maximumUnstableExcess =
                                    std::max(maximumUnstableExcess,
                                             evaluateCulmannUnstableExcessMeters(
                                                 totalScarpDropMeters, cumulativeRunMeters, faceCohesion, unitWeight));
                                currentIndex = nextIndex;
                                currentColumn = nextColumn;
                                currentRow = nextRow;
                            }
                        };
                        if (westSteep) {
                            evaluateCardinalScarpExcess(-1, 0, -1.0f, 0.0f);
                        }
                        if (eastSteep) {
                            evaluateCardinalScarpExcess(1, 0, 1.0f, 0.0f);
                        }
                        if (northSteep) {
                            evaluateCardinalScarpExcess(0, -1, 0.0f, -1.0f);
                        }
                        if (southSteep) {
                            evaluateCardinalScarpExcess(0, 1, 0.0f, 1.0f);
                        }
                        if (maximumUnstableExcess > 0.0f) {
                            spalledMeters = maximumSpallFractionPerStep * maximumUnstableExcess;
                        }
                    }
                }
                spallData[center] = spalledMeters;

                // B) Cohesionless granular Roering (1999) nonlinear transport (strictly zero flux when
                // donorGranular==0).
                const auto computeGranularRoeringFaceFlux = [&](std::size_t neighbor, float faceSpacing,
                                                                float faceLength) noexcept -> float {
                    const float neighborGranular = granularData[neighbor];
                    if (!(centerGranular > 1.0e-5f) && !(neighborGranular > 1.0e-5f)) {
                        return 0.0f;
                    }
                    const float deltaElevation = elevationData[neighbor] - centerElevation;
                    if (deltaElevation == 0.0f) {
                        return 0.0f;
                    }
                    const bool flowsFromCenter = deltaElevation < 0.0f;
                    const std::size_t donor = flowsFromCenter ? center : neighbor;
                    const float donorGranular = flowsFromCenter ? centerGranular : std::max(neighborGranular, 0.0f);
                    if (!(donorGranular > 1.0e-5f)) {
                        return 0.0f;
                    }
                    const float slope = deltaElevation / faceSpacing;
                    const float slopeRatioSquared = (slope * slope) * inverseDryReposeSlopeSquared;
                    const float normalizedRatio = slopeRatioSquared * inverseMaximumRoeringSlopeRatioSquared;
                    const float boundedSlopeRatioSquared =
                        slopeRatioSquared / std::sqrt(1.0f + normalizedRatio * normalizedRatio);
                    const float nonlinearBoost = 1.0f / (1.0f - boundedSlopeRatioSquared);
                    const float granularMobility = donorGranular / (donorGranular + granularReference);
                    const float rawVolumeFlux =
                        -baseDiffusivity * granularMobility * nonlinearBoost * slope * faceLength;
                    const float minimumCellArea = std::min(cellAreaData[center], cellAreaData[neighbor]);
                    const float maximumStableVolume =
                        std::min(maximumStableFaceTransferFraction * minimumCellArea * std::abs(deltaElevation),
                                 maximumDonorGranularFaceFraction * cellAreaData[donor] * donorGranular);
                    const float fluxRatio = rawVolumeFlux / std::max(maximumStableVolume, 1.0e-6f);
                    return rawVolumeFlux / std::sqrt(1.0f + fluxRatio * fluxRatio);
                };

                if (column + 1U < side) {
                    const std::size_t east = center + 1U;
                    faceFluxEastData[center] =
                        computeGranularRoeringFaceFlux(east, 0.5f * (centerSpacingU + spacingUData[east]),
                                                       0.5f * (centerSpacingV + spacingVData[east]));
                } else {
                    faceFluxEastData[center] = 0.0f;
                }
                if (computeSouthRow) {
                    const std::size_t south = center + side;
                    faceFluxSouthData[center] =
                        computeGranularRoeringFaceFlux(south, 0.5f * (centerSpacingV + spacingVData[south]),
                                                       0.5f * (centerSpacingU + spacingUData[south]));
                } else {
                    faceFluxSouthData[center] = 0.0f;
                }
            }
        }
    });

    // Pass 2: exact finite-volume two-layer update conserving total intact + granular solid volume to float precision.
    runRegionalTileRowBatches(side, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * side;
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t center = rowOffset + column;
                const bool onOuterRim = (row == 0U || row + 1U == side || column == 0U || column + 1U == side);
                if (!closedDomain && onOuterRim) {
                    scratch.nextIntactElevationMeters[center] = intactElevationMetersInOut[center];
                    scratch.nextGranularThicknessMeters[center] = granularThicknessMetersInOut[center];
                    scratch.nextElevationMeters[center] = elevationMetersInOut[center];
                    scratch.nextExhumationDepthMeters[center] = exhumationDepthMetersInOut[center];
                    continue;
                }
                const float fluxWest = column > 0U ? scratch.faceFluxEastCubicMeters[center - 1U] : 0.0f;
                const float fluxEast = (column + 1U < side) ? scratch.faceFluxEastCubicMeters[center] : 0.0f;
                const float fluxNorth = row > 0U ? scratch.faceFluxSouthCubicMeters[center - side] : 0.0f;
                const float fluxSouth = (row + 1U < side) ? scratch.faceFluxSouthCubicMeters[center] : 0.0f;

                const float netVolumeCubicMeters = (fluxWest - fluxEast) + (fluxNorth - fluxSouth);
                const float deltaGranularTransportMeters =
                    netVolumeCubicMeters / std::max(cellAreaSquareMeters[center], 1.0f);
                const float spalledMeters = scratch.spallMeters[center];

                scratch.nextIntactElevationMeters[center] = intactElevationMetersInOut[center] - spalledMeters;
                scratch.nextGranularThicknessMeters[center] =
                    std::max(0.0f, granularThicknessMetersInOut[center] + spalledMeters + deltaGranularTransportMeters);
                // Because -spalledMeters + spalledMeters == 0 identically, net surface height changes strictly by
                // conservative granular transport while preserving any overlying mobile fluid thickness unchanged.
                scratch.nextElevationMeters[center] = elevationMetersInOut[center] + deltaGranularTransportMeters;
                scratch.nextExhumationDepthMeters[center] = exhumationDepthMetersInOut[center] + spalledMeters;
            }
        }
    });

    intactElevationMetersInOut.swap(scratch.nextIntactElevationMeters);
    granularThicknessMetersInOut.swap(scratch.nextGranularThicknessMeters);
    elevationMetersInOut.swap(scratch.nextElevationMeters);
    exhumationDepthMetersInOut.swap(scratch.nextExhumationDepthMeters);
}

} // namespace derivean::engine::regionalCrustCascade
