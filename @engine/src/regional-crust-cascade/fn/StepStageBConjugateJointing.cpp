#include "regional-crust-cascade/fn/StepStageBConjugateJointing.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/ReadRegionalCrustSourceCell.hpp"
#include "regional-crust-cascade/fn/RegionalTileSolverHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
constexpr std::size_t totalCells = regionalTileTotalCellCount;
constexpr float conjugateCosineFloat = static_cast<float>(andersonConjugateCosine);
constexpr float conjugateSineFloat = static_cast<float>(andersonConjugateSine);

} // namespace

StageBJointingPrecomputedFactors buildStageBJointingPrecomputedFactors(std::span<const float> spacingU,
                                                                       std::span<const float> spacingV,
                                                                       std::span<const float> rockCohesionPascals,
                                                                       core::WorkQueue* workQueue) {
    StageBJointingPrecomputedFactors factors{};
    if (spacingU.size() != totalCells || spacingV.size() != totalCells) {
        return factors;
    }
    factors.inverseSpacingU.resize(totalCells);
    factors.inverseSpacingV.resize(totalCells);
    const bool hasPerCellCohesion = rockCohesionPascals.size() == totalCells;
    const float referenceCohesionPascals = static_cast<float>(referenceIntactLaboratoryCohesionPascals);
    const float inverseReferenceCohesion = 1.0f / referenceCohesionPascals;
    if (hasPerCellCohesion) {
        factors.cohesionYieldSensitivity.resize(totalCells);
    }
    runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                factors.inverseSpacingU[center] = 1.0f / spacingU[center];
                factors.inverseSpacingV[center] = 1.0f / spacingV[center];
                if (hasPerCellCohesion) {
                    factors.cohesionYieldSensitivity[center] =
                        1.0f /
                        std::sqrt(std::clamp(rockCohesionPascals[center] * inverseReferenceCohesion, 0.35f, 2.5f));
                }
            }
        }
    });
    return factors;
}

void stepStageBConjugateJointingAndStratigraphy(
    std::span<const float> spacingU, std::span<const float> spacingV, std::span<const float> cellArea,
    std::span<const float> principalAxisU, std::span<const float> principalAxisV,
    std::span<const float> principalAnisotropy, std::span<const float> elevationMeters,
    std::span<const float> granularThicknessMeters, std::span<const float> initialDamage,
    const StageBStratigraphicProfileGrid& stratigraphy, std::span<const float> jointDamageIn,
    std::vector<float>& nextJointDamageOut, std::vector<float>& effectiveRockDamageOut,
    std::vector<float>& effectiveCompetenceOut, core::WorkQueue* workQueue, std::span<const float> rockCohesionPascals,
    const StageBJointingPrecomputedFactors* precomputed) {
    nextJointDamageOut.resize(totalCells);
    effectiveRockDamageOut.resize(totalCells);
    effectiveCompetenceOut.resize(totalCells);

    const bool hasStratigraphy = stratigraphy.horizonElevationMeters.size() == totalCells;
    const bool hasPerCellCohesion = rockCohesionPascals.size() == totalCells;
    const bool hasPrecomputedSpacings = precomputed != nullptr && precomputed->inverseSpacingU.size() == totalCells &&
                                        precomputed->inverseSpacingV.size() == totalCells;
    const bool hasPrecomputedCohesion =
        precomputed != nullptr && precomputed->cohesionYieldSensitivity.size() == totalCells;
    const float referenceCohesionPascals = static_cast<float>(referenceIntactLaboratoryCohesionPascals);

    const float* const elevationData = elevationMeters.data();
    const float* const jointData = jointDamageIn.data();

    runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            const bool onRowRim = (row == 0U || row + 1U == sideCells);
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                const float centerElevation = elevationData[center];
                const float stratumCompetence =
                    hasStratigraphy ? evaluateStratigraphicCompetenceAtDepth(
                                          static_cast<double>(stratigraphy.horizonElevationMeters[center]) -
                                              static_cast<double>(centerElevation),
                                          stratigraphy.upperLayerThicknessesMeters[center],
                                          stratigraphy.layerCompetence[center], 3.0f)
                                    : 0.75f;

                if (onRowRim || column == 0U || column + 1U == sideCells) {
                    const float jointNow = jointData[center];
                    nextJointDamageOut[center] = jointNow;
                    effectiveCompetenceOut[center] =
                        std::clamp(stratumCompetence * (1.0f - 0.62f * jointNow), 0.10f, 1.0f);
                    effectiveRockDamageOut[center] = std::clamp(
                        initialDamage[center] + (1.0f - initialDamage[center]) * 0.50f * jointNow, 0.0f, 1.0f);
                    continue;
                }

                const std::size_t west = center - 1U;
                const std::size_t east = center + 1U;
                const std::size_t north = center - sideCells;
                const std::size_t south = center + sideCells;

                const float inverseU =
                    hasPrecomputedSpacings ? precomputed->inverseSpacingU[center] : (1.0f / spacingU[center]);
                const float inverseV =
                    hasPrecomputedSpacings ? precomputed->inverseSpacingV[center] : (1.0f / spacingV[center]);
                const float inverseUSquared = inverseU * inverseU;
                const float inverseVSquared = inverseV * inverseV;
                const float quarterInverseUV = 0.25f * inverseU * inverseV;
                const float area = cellArea[center];

                const float axisU = principalAxisU[center];
                const float axisV = principalAxisV[center];
                const float strikeU = -axisV;
                const float strikeV = axisU;
                const float plusU = conjugateCosineFloat * axisU + conjugateSineFloat * strikeU;
                const float plusV = conjugateCosineFloat * axisV + conjugateSineFloat * strikeV;
                const float minusU = conjugateCosineFloat * axisU - conjugateSineFloat * strikeU;
                const float minusV = conjugateCosineFloat * axisV - conjugateSineFloat * strikeV;

                const float eastElevation = elevationData[east];
                const float westElevation = elevationData[west];
                const float southElevation = elevationData[south];
                const float northElevation = elevationData[north];
                const float slopeU = 0.5f * (eastElevation - westElevation) * inverseU;
                const float slopeV = 0.5f * (southElevation - northElevation) * inverseV;
                const float slopeSquared = slopeU * slopeU + slopeV * slopeV;

                const float heightUU = (eastElevation - 2.0f * centerElevation + westElevation) * inverseUSquared;
                const float heightVV = (southElevation - 2.0f * centerElevation + northElevation) * inverseVSquared;
                const float heightUV = ((elevationData[south + 1U] - elevationData[south - 1U]) -
                                        (elevationData[north + 1U] - elevationData[north - 1U])) *
                                       quarterInverseUV;

                // Tensile bending along conjugate planes & steep-wall chute vs buttress localization (Pollard & Aydin
                // 1988). Exposed bedrock above 18 deg concentrates fractures into concave chutes while convex rock ribs
                // shed debris and stand as angular buttresses; talus cover damps bedrock jointing.
                const float plusUSquared = plusU * plusU;
                const float doublePlusProductUV = 2.0f * plusU * plusV;
                const float plusVSquared = plusV * plusV;
                const float minusUSquared = minusU * minusU;
                const float doubleMinusProductUV = 2.0f * minusU * minusV;
                const float minusVSquared = minusV * minusV;

                const float curvaturePlus =
                    area * (plusUSquared * heightUU + doublePlusProductUV * heightUV + plusVSquared * heightVV);
                const float curvatureMinus =
                    area * (minusUSquared * heightUU + doubleMinusProductUV * heightUV + minusVSquared * heightVV);
                const float convexBending = std::max(0.0f, -curvaturePlus) + std::max(0.0f, -curvatureMinus);
                const float convexTerm =
                    convexBending > 0.0f ? (0.32f * (convexBending / (convexBending + 1.1f))) : 0.0f;

                float steepStressTerm = 0.0f;
                float buttressPreservation = 0.0f;
                const float jointNow = jointData[center];
                if (slopeSquared > 0.09f) {
                    const float steepExcess = slopeSquared - 0.09f;
                    const float steepCliffFactor = steepExcess / (steepExcess + 0.14f);
                    const float slopePlus = slopeU * plusU + slopeV * plusV;
                    const float slopeMinus = slopeU * minusU + slopeV * minusV;
                    const float conjugateSlopeAlignment =
                        (slopePlus * slopePlus + slopeMinus * slopeMinus) / (slopeSquared + 0.03f);

                    // Planform contour curvature: positive in concave couloir chutes, negative on convex rock ribs.
                    const float contourGate = slopeSquared / (slopeSquared + 0.04f);
                    const float contourCurvature =
                        contourGate * area *
                        (slopeV * slopeV * heightUU - 2.0f * slopeU * slopeV * heightUV + slopeU * slopeU * heightVV) /
                        (slopeSquared + 0.01f);
                    const float concaveChuteDrive =
                        contourCurvature > 0.0f ? (contourCurvature / (contourCurvature + 0.65f)) : 0.0f;
                    const float convexButtressResistance =
                        contourCurvature < 0.0f ? ((-contourCurvature) / ((-contourCurvature) + 0.85f)) : 0.0f;
                    steepStressTerm = steepCliffFactor * (0.42f * conjugateSlopeAlignment + 0.45f * concaveChuteDrive);
                    buttressPreservation = 0.14f * steepCliffFactor * convexButtressResistance * jointNow;
                }

                const float combinedDrive = convexTerm + steepStressTerm;
                float stressDrive = 0.0f;
                if (combinedDrive > 0.0f) {
                    const float bedrockExposure =
                        1.0f / (1.0f + 0.65f * std::max(granularThicknessMeters[center], 0.0f));
                    const float weakStratumDrive = 1.0f + 0.55f * (1.0f - stratumCompetence);
                    const float cohesionYieldSensitivity =
                        hasPrecomputedCohesion
                            ? precomputed->cohesionYieldSensitivity[center]
                            : (hasPerCellCohesion
                                   ? (1.0f / std::sqrt(std::clamp(
                                                 rockCohesionPascals[center] / referenceCohesionPascals, 0.35f, 2.5f)))
                                   : 1.0f);
                    stressDrive = bedrockExposure * weakStratumDrive * cohesionYieldSensitivity *
                                  (0.35f + 0.65f * principalAnisotropy[center]) * combinedDrive *
                                  (0.28f + 0.72f * initialDamage[center]);
                }

                const float jointUU = (jointData[east] - 2.0f * jointNow + jointData[west]) * inverseUSquared;
                const float jointVV = (jointData[south] - 2.0f * jointNow + jointData[north]) * inverseVSquared;
                const float jointUV = ((jointData[south + 1U] - jointData[south - 1U]) -
                                       (jointData[north + 1U] - jointData[north - 1U])) *
                                      quarterInverseUV;
                const float jointAlongPlus =
                    plusUSquared * jointUU + doublePlusProductUV * jointUV + plusVSquared * jointVV;
                const float jointAlongMinus =
                    minusUSquared * jointUU + doubleMinusProductUV * jointUV + minusVSquared * jointVV;
                const float jointAnisotropicLaplacian =
                    0.48f * (jointAlongPlus + jointAlongMinus) + 0.04f * (jointUU + jointVV);

                const float updatedJoint =
                    std::clamp(jointNow + 0.15f * area * jointAnisotropicLaplacian +
                                   0.28f * stressDrive * (1.0f - jointNow) - 0.025f * jointNow - buttressPreservation,
                               0.0f, 1.0f);
                nextJointDamageOut[center] = updatedJoint;
                effectiveCompetenceOut[center] =
                    std::clamp(stratumCompetence * (1.0f - 0.78f * updatedJoint), 0.10f, 1.0f);
                effectiveRockDamageOut[center] = std::clamp(
                    initialDamage[center] + (1.0f - initialDamage[center]) * 0.68f * updatedJoint, 0.0f, 1.0f);
            }
        }
    });
}

} // namespace derivean::engine::regionalCrustCascade
