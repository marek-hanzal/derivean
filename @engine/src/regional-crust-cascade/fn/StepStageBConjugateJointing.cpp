#include "regional-crust-cascade/fn/StepStageBConjugateJointing.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/ReadRegionalCrustSourceCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
constexpr std::size_t totalCells = regionalTileTotalCellCount;
constexpr float conjugateCosineFloat = static_cast<float>(andersonConjugateCosine);
constexpr float conjugateSineFloat = static_cast<float>(andersonConjugateSine);

template <typename Body> void runStageBRowBands(core::WorkQueue* workQueue, Body&& body) {
    constexpr std::uint32_t rowsPerBatch = 16U;
    const std::size_t batchCount = (static_cast<std::size_t>(sideCells) + rowsPerBatch - 1U) / rowsPerBatch;
    if (workQueue != nullptr && batchCount > 1U) {
        workQueue->runBatch(batchCount, [&](std::size_t batchIndex) noexcept {
            const std::uint32_t beginRow = static_cast<std::uint32_t>(batchIndex * rowsPerBatch);
            const std::uint32_t endRow = std::min(beginRow + rowsPerBatch, sideCells);
            body(beginRow, endRow);
        });
    } else {
        body(0U, sideCells);
    }
}

} // namespace

void stepStageBConjugateJointingAndStratigraphy(
    std::span<const float> spacingU, std::span<const float> spacingV, std::span<const float> cellArea,
    std::span<const float> principalAxisU, std::span<const float> principalAxisV,
    std::span<const float> principalAnisotropy, std::span<const float> elevationMeters,
    std::span<const float> talusThicknessMeters, std::span<const float> initialDamage,
    const StageBStratigraphicProfileGrid& stratigraphy, std::span<const float> jointDamageIn,
    std::vector<float>& nextJointDamageOut, std::vector<float>& effectiveRockDamageOut,
    std::vector<float>& effectiveCompetenceOut, core::WorkQueue* workQueue) {
    nextJointDamageOut.resize(totalCells);
    effectiveRockDamageOut.resize(totalCells);
    effectiveCompetenceOut.resize(totalCells);

    const bool hasStratigraphy = stratigraphy.horizonElevationMeters.size() == totalCells;

    runStageBRowBands(workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                const float stratumCompetence =
                    hasStratigraphy ? evaluateStratigraphicCompetenceAtDepth(
                                          static_cast<double>(stratigraphy.horizonElevationMeters[center]) -
                                              static_cast<double>(elevationMeters[center]),
                                          stratigraphy.upperLayerThicknessesMeters[center],
                                          stratigraphy.layerCompetence[center], 3.0f)
                                    : 0.75f;

                if (row == 0U || row + 1U == sideCells || column == 0U || column + 1U == sideCells) {
                    const float jointNow = jointDamageIn[center];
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

                const float inverseU = 1.0f / spacingU[center];
                const float inverseV = 1.0f / spacingV[center];
                const float area = cellArea[center];

                const float axisU = principalAxisU[center];
                const float axisV = principalAxisV[center];
                const float strikeU = -axisV;
                const float strikeV = axisU;
                const float plusU = conjugateCosineFloat * axisU + conjugateSineFloat * strikeU;
                const float plusV = conjugateCosineFloat * axisV + conjugateSineFloat * strikeV;
                const float minusU = conjugateCosineFloat * axisU - conjugateSineFloat * strikeU;
                const float minusV = conjugateCosineFloat * axisV - conjugateSineFloat * strikeV;

                const float centerElevation = elevationMeters[center];
                const float slopeU = 0.5f * (elevationMeters[east] - elevationMeters[west]) * inverseU;
                const float slopeV = 0.5f * (elevationMeters[south] - elevationMeters[north]) * inverseV;
                const float slopeSquared = slopeU * slopeU + slopeV * slopeV;

                const float heightUU =
                    (elevationMeters[east] - 2.0f * centerElevation + elevationMeters[west]) * (inverseU * inverseU);
                const float heightVV =
                    (elevationMeters[south] - 2.0f * centerElevation + elevationMeters[north]) * (inverseV * inverseV);
                const float heightUV = 0.25f *
                                       ((elevationMeters[south + 1U] - elevationMeters[south - 1U]) -
                                        (elevationMeters[north + 1U] - elevationMeters[north - 1U])) *
                                       (inverseU * inverseV);

                // Tensile bending along conjugate planes & steep-wall chute vs buttress localization (Pollard & Aydin
                // 1988). Exposed bedrock above 18 deg concentrates fractures into concave chutes while convex rock ribs
                // shed debris and stand as angular buttresses; talus cover damps bedrock jointing.
                const float curvaturePlus =
                    area * (plusU * plusU * heightUU + 2.0f * plusU * plusV * heightUV + plusV * plusV * heightVV);
                const float curvatureMinus = area * (minusU * minusU * heightUU + 2.0f * minusU * minusV * heightUV +
                                                     minusV * minusV * heightVV);
                const float convexBending = std::max(0.0f, -curvaturePlus) + std::max(0.0f, -curvatureMinus);
                const float slopePlus = slopeU * plusU + slopeV * plusV;
                const float slopeMinus = slopeU * minusU + slopeV * minusV;
                const float conjugateSlopeAlignment =
                    (slopePlus * slopePlus + slopeMinus * slopeMinus) / (slopeSquared + 0.03f);

                // Planform contour curvature: positive in concave couloir chutes, negative on convex rock ribs.
                float contourCurvature = 0.0f;
                if (slopeSquared > 0.04f) {
                    const float inverseSlopeSquared = 1.0f / slopeSquared;
                    contourCurvature =
                        area *
                        (slopeV * slopeV * heightUU - 2.0f * slopeU * slopeV * heightUV + slopeU * slopeU * heightVV) *
                        inverseSlopeSquared;
                }
                const float concaveChuteDrive =
                    std::max(0.0f, contourCurvature) / (std::max(0.0f, contourCurvature) + 0.65f);
                const float convexButtressResistance =
                    std::max(0.0f, -contourCurvature) / (std::max(0.0f, -contourCurvature) + 0.85f);

                const float bedrockExposure = 1.0f / (1.0f + 0.65f * std::max(talusThicknessMeters[center], 0.0f));
                const float steepExcess = std::max(0.0f, slopeSquared - 0.09f);
                const float steepCliffFactor = steepExcess / (steepExcess + 0.14f);
                const float weakStratumDrive = 1.0f + 0.55f * (1.0f - stratumCompetence);
                const float stressDrive = bedrockExposure * weakStratumDrive *
                                          (0.35f + 0.65f * principalAnisotropy[center]) *
                                          (0.32f * (convexBending / (convexBending + 1.1f)) +
                                           0.42f * steepCliffFactor * conjugateSlopeAlignment +
                                           0.45f * steepCliffFactor * concaveChuteDrive) *
                                          (0.28f + 0.72f * initialDamage[center]);

                const float jointNow = jointDamageIn[center];
                const float jointUU =
                    (jointDamageIn[east] - 2.0f * jointNow + jointDamageIn[west]) * (inverseU * inverseU);
                const float jointVV =
                    (jointDamageIn[south] - 2.0f * jointNow + jointDamageIn[north]) * (inverseV * inverseV);
                const float jointUV = 0.25f *
                                      ((jointDamageIn[south + 1U] - jointDamageIn[south - 1U]) -
                                       (jointDamageIn[north + 1U] - jointDamageIn[north - 1U])) *
                                      (inverseU * inverseV);
                const float jointAlongPlus =
                    plusU * plusU * jointUU + 2.0f * plusU * plusV * jointUV + plusV * plusV * jointVV;
                const float jointAlongMinus =
                    minusU * minusU * jointUU + 2.0f * minusU * minusV * jointUV + minusV * minusV * jointVV;
                const float jointAnisotropicLaplacian =
                    0.48f * (jointAlongPlus + jointAlongMinus) + 0.04f * (jointUU + jointVV);

                const float buttressPreservation = 0.14f * steepCliffFactor * convexButtressResistance * jointNow;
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
