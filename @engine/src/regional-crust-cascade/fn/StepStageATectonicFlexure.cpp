// Cohesive Stage A tectonic stress frame and conservative biharmonic flexure solver (341 lines): computes
// isotropic-safe principal stress/convergence fields without coordinate tie-breakers and advances two-pass
// volume-conserving biharmonic bending-moment flexure (div(alpha * grad(M)) + tectonic flux) with brittle damage
// localization.
#include "regional-crust-cascade/fn/StepStageATectonicFlexure.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/RegionalTileSolverHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
constexpr std::size_t totalCells = regionalTileTotalCellCount;
constexpr float conjugateCosineFloat = static_cast<float>(andersonConjugateCosine);
constexpr float conjugateSineFloat = static_cast<float>(andersonConjugateSine);
// Explicit 2D biharmonic CFL bound is 1 / 64 = 0.015625; 0.014 guarantees monotone high-k damping with zero ringing.
constexpr float biharmonicFlexureStepCoefficient = 0.014f;
constexpr float viscoelasticMembraneDampingCoefficient = 0.012f;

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
    fields.principalAnisotropy.assign(totalCells, 0.0f);

    const bool hasTangentBasis = fields.tangentUnitU.size() == totalCells && fields.tangentUnitV.size() == totalCells;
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

                // Pure rotationally invariant deviatoric strain + Artyushkov (1973) topographic stress tensor with
                // ZERO cube-face (U, V) tie-breaker bias.
                const float slopeU = (baseElevationMeters[east] - baseElevationMeters[west]) * inverseTwoU;
                const float slopeV = (baseElevationMeters[south] - baseElevationMeters[north]) * inverseTwoV;
                const float slopeSquared = slopeU * slopeU + slopeV * slopeV;
                const float damage = fields.initialDamage[center];
                const float topographicWeight = (0.35f + 0.65f * damage) / (0.015f * 0.015f + slopeSquared);

                const float tensorUU = strainUU * inverseReferenceRate + topographicWeight * slopeU * slopeU;
                const float tensorVV = strainVV * inverseReferenceRate + topographicWeight * slopeV * slopeV;
                const float tensorUV = strainUV * inverseReferenceRate + topographicWeight * slopeU * slopeV;
                const float halfDifference = 0.5f * (tensorUU - tensorVV);
                const float deviatoricRadius = std::hypot(halfDifference, tensorUV);
                if (deviatoricRadius > 1.0e-7f) {
                    const float halfAngle = 0.5f * std::atan2(tensorUV, halfDifference);
                    principalAxisUOut[center] = std::cos(halfAngle);
                    principalAxisVOut[center] = std::sin(halfAngle);
                    const float anisotropy =
                        deviatoricRadius / std::sqrt(deviatoricRadius * deviatoricRadius + 0.03f * 0.03f);
                    principalAnisotropyOut[center] = anisotropy;
                    fields.principalAnisotropy[center] = anisotropy;
                } else {
                    if (hasTangentBasis) {
                        constexpr glm::vec3 northPole{0.0f, 1.0f, 0.0f};
                        const float northU = glm::dot(northPole, fields.tangentUnitU[center]);
                        const float northV = glm::dot(northPole, fields.tangentUnitV[center]);
                        const float northLength = std::hypot(northU, northV);
                        if (northLength > 1.0e-6f) {
                            principalAxisUOut[center] = northU / northLength;
                            principalAxisVOut[center] = northV / northLength;
                        }
                    }
                    principalAnisotropyOut[center] = 0.0f;
                    fields.principalAnisotropy[center] = 0.0f;
                }

                const float slopeMagnitude = std::sqrt(slopeSquared);
                const float kinematicDrive = std::hypot(smoothConvergence, smoothShear);
                const float rawActivity = damage * (0.62f * (slopeMagnitude / (slopeMagnitude + 0.020f)) +
                                                    0.38f * (kinematicDrive / (0.25f + kinematicDrive)));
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
    nextDeflectionScratch.assign(totalCells, 0.0f);
    nextMomentScratch.assign(totalCells, 0.0f);
    deltaDeflectionOut.assign(totalCells, 0.0f);

    const bool hasAnisotropyField = fields.principalAnisotropy.size() == totalCells;
    std::vector<float> tectonicFluxSquareMetersU(totalCells, 0.0f);
    std::vector<float> tectonicFluxSquareMetersV(totalCells, 0.0f);

    // Pass 1 (stencil radius 1): compute true discrete bending moment M = -A * laplacian_eff(w) and update strike-
    // aligned brittle damage plus conservative flexural stress flux. Strictly isotropic when anisotropy == 0.
    runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                const float activity = fields.tectonicActivity[center];
                if (row == 0U || row + 1U == sideCells || column == 0U || column + 1U == sideCells ||
                    !(activity > 1.0e-6f)) {
                    nextDamageOut[center] = damage[center];
                    nextMomentScratch[center] = 0.0f;
                    continue;
                }

                const std::size_t west = center - 1U;
                const std::size_t east = center + 1U;
                const std::size_t north = center - sideCells;
                const std::size_t south = center + sideCells;
                const float inverseU = 1.0f / std::max(fields.spacingU[center], 1.0f);
                const float inverseV = 1.0f / std::max(fields.spacingV[center], 1.0f);
                const float cellArea = std::max(fields.cellArea[center], 1.0f);

                const float axisU = principalAxisU[center];
                const float axisV = principalAxisV[center];
                const float strikeU = -axisV;
                const float strikeV = axisU;
                const float anisotropy =
                    hasAnisotropyField ? std::clamp(fields.principalAnisotropy[center], 0.0f, 1.0f) : 0.0f;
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

                const float slopeU = 0.5f * (elevationMeters[east] - elevationMeters[west]) * inverseU;
                const float slopeV = 0.5f * (elevationMeters[south] - elevationMeters[north]) * inverseV;
                const float slopeAxis = slopeU * axisU + slopeV * axisV;
                const float slopePlus = slopeU * plusU + slopeV * plusV;
                const float slopeMinus = slopeU * minusU + slopeV * minusV;
                const float isotropicSlopeSquared = slopeU * slopeU + slopeV * slopeV;

                float damageUU = 0.0f;
                float damageVV = 0.0f;
                float damageUV = 0.0f;
                secondDerivatives(damage, damageUU, damageVV, damageUV);
                const float damageIsotropicLaplacian = damageUU + damageVV;
                const float damageStrikeLaplacian =
                    projectDirectionalCurvature(strikeU, strikeV, damageUU, damageVV, damageUV);
                const float blendedDamageLaplacian =
                    (1.0f - anisotropy) * damageIsotropicLaplacian +
                    anisotropy * (0.85f * damageStrikeLaplacian + 0.15f * damageIsotropicLaplacian);

                const float damageNow = damage[center];
                const float conjugateSlopeSquared = slopePlus * slopePlus + slopeMinus * slopeMinus;
                const float normalizedCohesion = std::clamp(
                    fields.rockCohesionPascals[center] / static_cast<float>(referenceIntactLaboratoryCohesionPascals),
                    0.35f, 2.5f);
                const float yieldSensitivity = 1.0f / std::sqrt(normalizedCohesion);
                const float anisotropicShearSource =
                    slopeAxis * slopeAxis / (0.06f * 0.06f + slopeAxis * slopeAxis) +
                    0.55f * conjugateSlopeSquared / (0.08f * 0.08f + conjugateSlopeSquared);
                const float isotropicShearSource =
                    1.25f * isotropicSlopeSquared / (0.06f * 0.06f + isotropicSlopeSquared);
                const float shearBandSource =
                    activity * yieldSensitivity *
                    ((1.0f - anisotropy) * isotropicShearSource + anisotropy * anisotropicShearSource) *
                    (1.0f - damageNow);
                nextDamageOut[center] =
                    std::clamp(damageNow + 0.14f * cellArea * blendedDamageLaplacian + 0.09f * shearBandSource -
                                   0.03f * (damageNow - fields.initialDamage[center]),
                               0.0f, 1.0f);

                // Discrete thin-plate bending moment M = -A * laplacian_eff(w) (Turcotte & Schubert 2014).
                float deflectionUU = 0.0f;
                float deflectionVV = 0.0f;
                float deflectionUV = 0.0f;
                secondDerivatives(deflectionInOut, deflectionUU, deflectionVV, deflectionUV);
                const float isotropicCurvature = deflectionUU + deflectionVV;
                const float anisotropicCurvature =
                    0.62f * projectDirectionalCurvature(axisU, axisV, deflectionUU, deflectionVV, deflectionUV) +
                    0.16f * (projectDirectionalCurvature(plusU, plusV, deflectionUU, deflectionVV, deflectionUV) +
                             projectDirectionalCurvature(minusU, minusV, deflectionUU, deflectionVV, deflectionUV)) +
                    0.06f * isotropicCurvature;
                const float effectiveCurvature =
                    (1.0f - anisotropy) * isotropicCurvature + anisotropy * anisotropicCurvature;
                nextMomentScratch[center] = -cellArea * effectiveCurvature;

                // Conservative flexural tectonic forcing flux strictly gated on active convergence so static
                // passive escarpments (localConvergence <= 0) never pump spurious double-shoulder corrugations.
                const float localConvergence = std::max(0.0f, convergence[center]);
                const float slopeMagnitude = std::sqrt(isotropicSlopeSquared);
                if (slopeMagnitude > 1.0e-5f && localConvergence > 1.0e-6f) {
                    const float yieldScale = fields.flexuralYieldScale[center];
                    const float forcingStrength = activity * (0.35f * localConvergence) * std::min(yieldScale, 260.0f) *
                                                  (slopeMagnitude / (slopeMagnitude + 0.06f)) * std::sqrt(cellArea) *
                                                  0.08f;
                    const float unitSlopeU = slopeU / slopeMagnitude;
                    const float unitSlopeV = slopeV / slopeMagnitude;
                    tectonicFluxSquareMetersU[center] = forcingStrength * unitSlopeU;
                    tectonicFluxSquareMetersV[center] = forcingStrength * unitSlopeV;
                }
            }
        }
    });

    // Pass 2 (stencil radius 1): staggered-face finite-volume biharmonic shear force Q = -grad(M) giving
    // div(Q) = +laplacian(M) = -nabla^4 w, combined with conservative tectonic flux so sum(A_i * delta_w_i) == 0.
    std::vector<float> faceFluxEastCubicMeters(totalCells, 0.0f);
    std::vector<float> faceFluxSouthCubicMeters(totalCells, 0.0f);
    runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        const std::uint32_t firstInteriorRow = std::max(beginRow, 1U);
        const std::uint32_t lastInteriorRow = std::min(endRow, sideCells - 1U);
        for (std::uint32_t row = firstInteriorRow; row < lastInteriorRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 1U; column + 1U < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                const float centerActivity = fields.tectonicActivity[center];
                if (column + 2U < sideCells) {
                    const std::size_t east = center + 1U;
                    const float faceActivity = std::min(centerActivity, fields.tectonicActivity[east]);
                    if (faceActivity > 1.0e-6f) {
                        const float faceSpacingU =
                            std::max(0.5f * (fields.spacingU[center] + fields.spacingU[east]), 1.0f);
                        const float faceLengthV =
                            std::max(0.5f * (fields.spacingV[center] + fields.spacingV[east]), 1.0f);
                        const float faceArea = faceSpacingU * faceLengthV;
                        const float biharmonicFlux =
                            -biharmonicFlexureStepCoefficient * faceActivity * faceArea *
                            ((nextMomentScratch[east] - nextMomentScratch[center]) / faceSpacingU) * faceLengthV;
                        const float membraneFlux = -viscoelasticMembraneDampingCoefficient * faceActivity *
                                                   ((deflectionInOut[east] - deflectionInOut[center]) / faceSpacingU) *
                                                   faceLengthV * faceSpacingU;
                        const float tectonicFlux =
                            0.5f * (tectonicFluxSquareMetersU[center] + tectonicFluxSquareMetersU[east]) * faceLengthV;
                        const float maximumFlux =
                            0.25f * faceArea *
                            std::min(fields.flexuralYieldScale[center], fields.flexuralYieldScale[east]);
                        faceFluxEastCubicMeters[center] =
                            std::clamp(biharmonicFlux + membraneFlux + tectonicFlux, -maximumFlux, maximumFlux);
                    }
                }
                if (row + 2U < sideCells) {
                    const std::size_t south = center + sideCells;
                    const float faceActivity = std::min(centerActivity, fields.tectonicActivity[south]);
                    if (faceActivity > 1.0e-6f) {
                        const float faceSpacingV =
                            std::max(0.5f * (fields.spacingV[center] + fields.spacingV[south]), 1.0f);
                        const float faceLengthU =
                            std::max(0.5f * (fields.spacingU[center] + fields.spacingU[south]), 1.0f);
                        const float faceArea = faceSpacingV * faceLengthU;
                        const float biharmonicFlux =
                            -biharmonicFlexureStepCoefficient * faceActivity * faceArea *
                            ((nextMomentScratch[south] - nextMomentScratch[center]) / faceSpacingV) * faceLengthU;
                        const float membraneFlux = -viscoelasticMembraneDampingCoefficient * faceActivity *
                                                   ((deflectionInOut[south] - deflectionInOut[center]) / faceSpacingV) *
                                                   faceLengthU * faceSpacingV;
                        const float tectonicFlux =
                            0.5f * (tectonicFluxSquareMetersV[center] + tectonicFluxSquareMetersV[south]) * faceLengthU;
                        const float maximumFlux =
                            0.25f * faceArea *
                            std::min(fields.flexuralYieldScale[center], fields.flexuralYieldScale[south]);
                        faceFluxSouthCubicMeters[center] =
                            std::clamp(biharmonicFlux + membraneFlux + tectonicFlux, -maximumFlux, maximumFlux);
                    }
                }
            }
        }
    });

    runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                if (row == 0U || row + 1U == sideCells || column == 0U || column + 1U == sideCells) {
                    nextDeflectionScratch[center] = deflectionInOut[center];
                    continue;
                }
                const float netVolumeCubicMeters =
                    (faceFluxEastCubicMeters[center - 1U] - faceFluxEastCubicMeters[center]) +
                    (faceFluxSouthCubicMeters[center - sideCells] - faceFluxSouthCubicMeters[center]);
                const float deltaMeters = netVolumeCubicMeters / std::max(fields.cellArea[center], 1.0f);
                nextDeflectionScratch[center] = deflectionInOut[center] + deltaMeters;
                deltaDeflectionOut[center] = deltaMeters;
            }
        }
    });

    deflectionInOut.swap(nextDeflectionScratch);
    bendingMomentInOut.swap(nextMomentScratch);
}

} // namespace derivean::engine::regionalCrustCascade
