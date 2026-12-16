#include "regional-crust-cascade/fn/StepStageATectonicFlexure.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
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

[[nodiscard]] inline float projectDirectionalCurvature(float directionU, float directionV, float secondDerivativeUU,
                                                       float secondDerivativeVV, float secondDerivativeUV) noexcept {
    return directionU * directionU * secondDerivativeUU + 2.0f * directionU * directionV * secondDerivativeUV +
           directionV * directionV * secondDerivativeVV;
}

} // namespace

void computeStageATectonicStressField(std::span<const float> baseElevationMeters, StageAKinematicFields& fields,
                                      std::vector<float>& principalAxisUOut, std::vector<float>& principalAxisVOut,
                                      std::vector<float>& principalAnisotropyOut, std::vector<float>& convergenceOut,
                                      core::WorkQueue* workQueue) {
    principalAxisUOut.assign(totalCells, 1.0f);
    principalAxisVOut.assign(totalCells, 0.0f);
    principalAnisotropyOut.assign(totalCells, 0.0f);
    convergenceOut.assign(totalCells, 0.0f);
    fields.tectonicActivity.assign(totalCells, 0.0f);
    fields.shearMagnitude.assign(totalCells, 0.0f);

    const float inverseReferenceRate = static_cast<float>(1.0 / referenceTectonicStrainRatePerSecond);
    runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::uint32_t northRow = row > 0U ? (row - 1U) : 0U;
            const std::uint32_t southRow = (row + 1U < sideCells) ? (row + 1U) : (sideCells - 1U);
            const float spanVScale = static_cast<float>(southRow - northRow);
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::uint32_t westColumn = column > 0U ? (column - 1U) : 0U;
                const std::uint32_t eastColumn = (column + 1U < sideCells) ? (column + 1U) : (sideCells - 1U);
                const float spanUScale = static_cast<float>(eastColumn - westColumn);
                const std::size_t center = rowOffset + column;
                const std::size_t west = rowOffset + westColumn;
                const std::size_t east = rowOffset + eastColumn;
                const std::size_t north = static_cast<std::size_t>(northRow) * sideCells + column;
                const std::size_t south = static_cast<std::size_t>(southRow) * sideCells + column;

                const float inverseTwoU = 1.0f / std::max(spanUScale * fields.spacingU[center], 1.0f);
                const float inverseTwoV = 1.0f / std::max(spanVScale * fields.spacingV[center], 1.0f);

                const float strainUU = (fields.velocityU[east] - fields.velocityU[west]) * inverseTwoU;
                const float strainVV = (fields.velocityV[south] - fields.velocityV[north]) * inverseTwoV;
                const float strainUV = 0.5f * ((fields.velocityU[south] - fields.velocityU[north]) * inverseTwoV +
                                               (fields.velocityV[east] - fields.velocityV[west]) * inverseTwoU);
                const float rawConvergence = -(strainUU + strainVV) * inverseReferenceRate;
                const float rawShear = std::hypot(strainUU - strainVV, 2.0f * strainUV) * inverseReferenceRate;
                const float smoothConvergence = rawConvergence / std::sqrt(1.0f + rawConvergence * rawConvergence);
                const float smoothShear = rawShear / std::sqrt(1.0f + rawShear * rawShear);
                convergenceOut[center] = smoothConvergence;
                fields.shearMagnitude[center] = smoothShear;

                // Regional pre-crater Artyushkov (1973) topographic deviatoric stress + gentle rotational/tidal
                // background tie-breaker so mid-plate Hadean bedrock possesses coherent regional joint orientation.
                const float slopeU = (baseElevationMeters[east] - baseElevationMeters[west]) * inverseTwoU;
                const float slopeV = (baseElevationMeters[south] - baseElevationMeters[north]) * inverseTwoV;
                const float slopeSquared = slopeU * slopeU + slopeV * slopeV;
                const float damage = fields.initialDamage[center];
                const float topographicWeight = (0.35f + 0.65f * damage) / (0.015f * 0.015f + slopeSquared);

                const float tensorUU = strainUU * inverseReferenceRate + topographicWeight * slopeU * slopeU + 0.02f;
                const float tensorVV = strainVV * inverseReferenceRate + topographicWeight * slopeV * slopeV - 0.02f;
                const float tensorUV = strainUV * inverseReferenceRate + topographicWeight * slopeU * slopeV + 0.008f;
                const float halfDifference = 0.5f * (tensorUU - tensorVV);
                const float deviatoricRadius = std::hypot(halfDifference, tensorUV);
                const float halfAngle = 0.5f * std::atan2(tensorUV, halfDifference);
                principalAxisUOut[center] = std::cos(halfAngle);
                principalAxisVOut[center] = std::sin(halfAngle);
                principalAnisotropyOut[center] =
                    deviatoricRadius / std::sqrt(deviatoricRadius * deviatoricRadius + 0.03f * 0.03f);

                const float slopeMagnitude = std::sqrt(slopeSquared);
                const float kinematicDrive = std::hypot(smoothConvergence, smoothShear);
                const float rawActivity = damage * (0.55f * (slopeMagnitude / (slopeMagnitude + 0.025f)) +
                                                    0.45f * (kinematicDrive / (0.25f + kinematicDrive)));
                fields.tectonicActivity[center] = std::clamp(rawActivity, 0.0f, 1.0f);
            }
        }
    });
}

void stepStageAFlexuralAndDamageLocalization(const StageAKinematicFields& fields, std::span<const float> principalAxisU,
                                             std::span<const float> principalAxisV, std::span<const float> convergence,
                                             std::span<const float> elevationMeters, std::span<const float> damage,
                                             std::vector<float>& deflectionInOut,
                                             std::vector<float>& bendingMomentInOut, std::vector<float>& nextDamageOut,
                                             std::vector<float>& nextDeflectionScratch,
                                             std::vector<float>& nextMomentScratch,
                                             std::vector<float>& deltaDeflectionOut, core::WorkQueue* workQueue) {
    nextDamageOut.resize(totalCells);
    nextDeflectionScratch.resize(totalCells);
    nextMomentScratch.resize(totalCells);
    deltaDeflectionOut.assign(totalCells, 0.0f);

    runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                const float activity = fields.tectonicActivity[center];
                if (row == 0U || row + 1U == sideCells || column == 0U || column + 1U == sideCells ||
                    !(activity > 1.0e-6f)) {
                    nextDamageOut[center] = damage[center];
                    nextDeflectionScratch[center] = deflectionInOut[center];
                    nextMomentScratch[center] = bendingMomentInOut[center];
                    continue;
                }

                const std::size_t west = center - 1U;
                const std::size_t east = center + 1U;
                const std::size_t north = center - sideCells;
                const std::size_t south = center + sideCells;
                const float inverseU = 1.0f / fields.spacingU[center];
                const float inverseV = 1.0f / fields.spacingV[center];
                const float cellArea = fields.cellArea[center];

                const float axisU = principalAxisU[center];
                const float axisV = principalAxisV[center];
                const float strikeU = -axisV;
                const float strikeV = axisU;
                const float plusU = conjugateCosineFloat * axisU + conjugateSineFloat * strikeU;
                const float plusV = conjugateCosineFloat * axisV + conjugateSineFloat * strikeV;
                const float minusU = conjugateCosineFloat * axisU - conjugateSineFloat * strikeU;
                const float minusV = conjugateCosineFloat * axisV - conjugateSineFloat * strikeV;

                const auto secondDerivatives = [&](std::span<const float> grid, float& derivativeUU,
                                                   float& derivativeVV, float& derivativeUV) noexcept {
                    const float centerValue = grid[center];
                    derivativeUU = (grid[east] - 2.0f * centerValue + grid[west]) * (inverseU * inverseU);
                    derivativeVV = (grid[south] - 2.0f * centerValue + grid[north]) * (inverseV * inverseV);
                    derivativeUV = 0.25f *
                                   ((grid[south + 1U] - grid[south - 1U]) - (grid[north + 1U] - grid[north - 1U])) *
                                   (inverseU * inverseV);
                };

                float heightUU = 0.0f;
                float heightVV = 0.0f;
                float heightUV = 0.0f;
                secondDerivatives(elevationMeters, heightUU, heightVV, heightUV);
                const float slopeU = 0.5f * (elevationMeters[east] - elevationMeters[west]) * inverseU;
                const float slopeV = 0.5f * (elevationMeters[south] - elevationMeters[north]) * inverseV;
                const float slopeAxis = slopeU * axisU + slopeV * axisV;
                const float slopePlus = slopeU * plusU + slopeV * plusV;
                const float slopeMinus = slopeU * minusU + slopeV * minusV;

                float damageUU = 0.0f;
                float damageVV = 0.0f;
                float damageUV = 0.0f;
                secondDerivatives(damage, damageUU, damageVV, damageUV);
                const float damageStrikeLaplacian =
                    projectDirectionalCurvature(strikeU, strikeV, damageUU, damageVV, damageUV);
                const float damageNow = damage[center];
                const float conjugateSlopeSquared = slopePlus * slopePlus + slopeMinus * slopeMinus;
                const float normalizedCohesion = std::clamp(
                    fields.rockCohesionPascals[center] / static_cast<float>(referenceIntactLaboratoryCohesionPascals),
                    0.35f, 2.5f);
                const float yieldSensitivity = 1.0f / std::sqrt(normalizedCohesion);
                const float shearBandSource =
                    activity * yieldSensitivity *
                    (slopeAxis * slopeAxis / (0.06f * 0.06f + slopeAxis * slopeAxis) +
                     0.55f * conjugateSlopeSquared / (0.08f * 0.08f + conjugateSlopeSquared)) *
                    (1.0f - damageNow);
                nextDamageOut[center] = std::clamp(
                    damageNow + 0.14f * cellArea * (0.85f * damageStrikeLaplacian + 0.15f * (damageUU + damageVV)) +
                        0.09f * shearBandSource - 0.03f * (damageNow - fields.initialDamage[center]),
                    0.0f, 1.0f);

                float deflectionUU = 0.0f;
                float deflectionVV = 0.0f;
                float deflectionUV = 0.0f;
                secondDerivatives(deflectionInOut, deflectionUU, deflectionVV, deflectionUV);
                const float anisotropicFlexure =
                    cellArea *
                    (0.62f * projectDirectionalCurvature(axisU, axisV, deflectionUU, deflectionVV, deflectionUV) +
                     0.16f * (projectDirectionalCurvature(plusU, plusV, deflectionUU, deflectionVV, deflectionUV) +
                              projectDirectionalCurvature(minusU, minusV, deflectionUU, deflectionVV, deflectionUV)) +
                     0.06f * (deflectionUU + deflectionVV));
                const float deflectionNow = deflectionInOut[center];
                const float momentNow = bendingMomentInOut[center];
                nextMomentScratch[center] =
                    0.65f * momentNow +
                    0.35f * (anisotropicFlexure + fields.flexuralWavenumberSquared[center] * deflectionNow);

                const float curvatureAxis =
                    cellArea * projectDirectionalCurvature(axisU, axisV, heightUU, heightVV, heightUV);
                const float curvatureConjugate =
                    0.5f * cellArea *
                    (projectDirectionalCurvature(plusU, plusV, heightUU, heightVV, heightUV) +
                     projectDirectionalCurvature(minusU, minusV, heightUU, heightVV, heightUV));
                const float damageGradientU = 0.5f * (damage[east] - damage[west]) * inverseU;
                const float damageGradientV = 0.5f * (damage[south] - damage[north]) * inverseV;
                const float damageGradientAxis =
                    (damageGradientU * axisU + damageGradientV * axisV) * std::sqrt(cellArea);

                const float localConvergence = convergence[center];
                const float localShear = fields.shearMagnitude[center];
                const float asymmetricRamp = (0.55f + 0.45f * localConvergence) * std::tanh(slopeAxis / 0.08f) *
                                             std::abs(damageGradientAxis) * 32.0f;
                const float boundedCurvatureAxis = 12.0f * std::tanh(curvatureAxis / 12.0f);
                const float boundedCurvatureConjugate = 12.0f * std::tanh(curvatureConjugate / 12.0f);
                const float curvatureDrive = -0.10f * (1.25f + 0.45f * localConvergence) * boundedCurvatureAxis -
                                             0.10f * (0.60f + 0.55f * localShear) * boundedCurvatureConjugate;
                const float tectonicForcing = activity * std::clamp(curvatureDrive + asymmetricRamp, -20.0f, 20.0f);

                const float yieldScale = fields.flexuralYieldScale[center];
                const float cubicSaturation = 0.14f * (deflectionNow * deflectionNow * deflectionNow) /
                                              (yieldScale * yieldScale + deflectionNow * deflectionNow);
                // Viscoelastic flexural Laplacian damping suppresses high-wavenumber biharmonic side-lobes when intact
                // cohesive bedrock is preserved without Roering diffusion (Turcotte & Schubert 2014).
                const float deltaDeflection = 0.22f * (tectonicForcing + 0.35f * anisotropicFlexure -
                                                       0.24f * momentNow - 0.16f * deflectionNow - cubicSaturation);
                const float updatedDeflection =
                    std::clamp(deflectionNow + deltaDeflection, -2.0f * yieldScale, 2.0f * yieldScale);
                nextDeflectionScratch[center] = updatedDeflection;
                deltaDeflectionOut[center] = updatedDeflection - deflectionNow;
            }
        }
    });

    deflectionInOut.swap(nextDeflectionScratch);
    bendingMomentInOut.swap(nextMomentScratch);
}

} // namespace derivean::engine::regionalCrustCascade
