#include "regional-crust-cascade/fn/ApplyStageBBrittleScarpSharpening.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateCrustalFabricHeterogeneity.hpp"
#include "regional-crust-cascade/fn/EvaluateStageCOutcropMicroRelief.hpp"
#include "regional-crust-cascade/fn/RegionalTileSolverHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
constexpr std::size_t totalCells = regionalTileTotalCellCount;
constexpr float squareRootOfEulerFloat = 1.64872127f;

} // namespace

void applyStageBBrittleScarpSharpening(const RegionalCrustSourceView& sourceView,
                                       std::span<const core::Vector3Double> cellUnitDirections,
                                       std::span<const float> cellSpacingMetersU,
                                       std::span<const float> cellSpacingMetersV,
                                       std::span<const float> cellAreaSquareMeters,
                                       std::span<const float> rockCohesionPascals, RegionalCrustTile& tileInOut,
                                       core::WorkQueue* workQueue) {
    if (tileInOut.isTriviallyFlat || cellUnitDirections.size() != totalCells ||
        cellSpacingMetersU.size() != totalCells || cellSpacingMetersV.size() != totalCells ||
        cellAreaSquareMeters.size() != totalCells || tileInOut.intactElevationMeters.size() != totalCells ||
        tileInOut.elevationMeters.size() != totalCells || tileInOut.rockDamage.size() != totalCells ||
        tileInOut.caprockCompetence.size() != totalCells || tileInOut.granularThicknessMeters.size() != totalCells) {
        return;
    }

    // Fast pre-check: skip entirely on flat or undamaged tiles (zero cost on smooth/molten tiles).
    bool anyActiveSteepDamagedCell = false;
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        if (tileInOut.rockDamage[cellIndex] > 0.04f) {
            anyActiveSteepDamagedCell = true;
            break;
        }
    }
    if (!anyActiveSteepDamagedCell) {
        return;
    }

    const CrustalFabricBasisSet fabricBasis = buildCrustalFabricBasisSet(resolveRegionalCrustFabricSeed(sourceView));
    const double planetRadiusMeters = std::max(sourceView.planetRadiusMeters, 1'000.0);
    const bool hasFluidGrid = tileInOut.emplacedFluidThicknessMeters.size() == totalCells;
    const bool hasImpactBrecciaGrid = tileInOut.hasImpactBreccia && tileInOut.impactBrecciaDamage.size() == totalCells;
    const bool hasCohesionGrid = rockCohesionPascals.size() == totalCells;
    const float referenceCohesionPascals = static_cast<float>(referenceIntactLaboratoryCohesionPascals);
    const float conjugateCosineFloat = static_cast<float>(andersonConjugateCosine);
    const float conjugateSineFloat = static_cast<float>(andersonConjugateSine);
    const bool hasPrincipalAxes = tileInOut.principalAxisU.size() == totalCells &&
                                  tileInOut.principalAxisV.size() == totalCells &&
                                  tileInOut.principalAnisotropy.size() == totalCells;

    std::vector<float> fluxSquareMetersU(totalCells, 0.0f);
    std::vector<float> fluxSquareMetersV(totalCells, 0.0f);

    // Pass 1 (stencil radius 1): evaluate uphill shock-sharpening flux along steep damaged intact bedrock ramps.
    runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            if (row == 0U || row + 1U == sideCells) {
                continue;
            }
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 1U; column + 1U < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                const float damage = tileInOut.rockDamage[center];
                const float damageGate = smoothRampZeroOne(damage, 0.04f, 0.26f);
                if (!(damageGate > 0.0f)) {
                    continue;
                }
                const float craterSuppression =
                    hasImpactBrecciaGrid
                        ? (1.0f - smoothRampZeroOne(tileInOut.impactBrecciaDamage[center], 0.04f, 0.35f))
                        : 1.0f;
                if (!(craterSuppression > 0.0f)) {
                    continue;
                }
                const float dryGate =
                    hasFluidGrid
                        ? (1.0f - smoothRampZeroOne(tileInOut.emplacedFluidThicknessMeters[center], 0.005f, 0.08f))
                        : 1.0f;
                if (!(dryGate > 0.0f)) {
                    continue;
                }

                const float spacingU = std::max(cellSpacingMetersU[center], 1.0f);
                const float spacingV = std::max(cellSpacingMetersV[center], 1.0f);
                const float inverseU = 1.0f / spacingU;
                const float inverseV = 1.0f / spacingV;

                const float centerIntact = tileInOut.intactElevationMeters[center];
                const float westIntact = tileInOut.intactElevationMeters[center - 1U];
                const float eastIntact = tileInOut.intactElevationMeters[center + 1U];
                const float northIntact = tileInOut.intactElevationMeters[center - sideCells];
                const float southIntact = tileInOut.intactElevationMeters[center + sideCells];

                const float slopeU = 0.5f * (eastIntact - westIntact) * inverseU;
                const float slopeV = 0.5f * (southIntact - northIntact) * inverseV;
                const float slopeMagnitude = std::hypot(slopeU, slopeV);
                const float slopeGate = smoothRampZeroOne(slopeMagnitude, 0.16f, 0.42f);
                if (!(slopeGate > 0.0f)) {
                    continue;
                }
                const float ceilingGate = 1.0f - smoothRampZeroOne(slopeMagnitude, 1.15f, 2.05f);
                if (!(ceilingGate > 0.0f)) {
                    continue;
                }

                const float unitU = slopeU / slopeMagnitude;
                const float unitV = slopeV / slopeMagnitude;
                const float derivativeUU = (eastIntact - 2.0f * centerIntact + westIntact) * (inverseU * inverseU);
                const float derivativeVV = (southIntact - 2.0f * centerIntact + northIntact) * (inverseV * inverseV);
                const float derivativeUV = 0.25f *
                                           ((tileInOut.intactElevationMeters[center + sideCells + 1U] -
                                             tileInOut.intactElevationMeters[center + sideCells - 1U]) -
                                            (tileInOut.intactElevationMeters[center - sideCells + 1U] -
                                             tileInOut.intactElevationMeters[center - sideCells - 1U])) *
                                           (inverseU * inverseV);
                const float curvatureAlongSlope =
                    unitU * unitU * derivativeUU + 2.0f * unitU * unitV * derivativeUV + unitV * unitV * derivativeVV;

                // Focus sharpening onto the steepest intact bedrock ramp band (scarpHalfWidth = 52 m = 3.25 cells ->
                // smooth zero-aliasing Stage B cliff brow & toe) with 240 m spur/couloir competence modulation.
                constexpr float scarpHalfWidthMeters = 52.0f;
                constexpr float focusScaleMeters = 4'200.0f;
                const float baseInflectionRatio =
                    (focusScaleMeters * curvatureAlongSlope) / std::hypot(slopeMagnitude, 0.24f);
                // Early-out before 3D fabric noise whenever |baseInflectionRatio| exceeds sqrt(40) + 0.38 = 6.705
                // (where exp(-20) = 2e-9 -> < 1e-7 m, eliminating Gaussian-tail truncation steps).
                if (std::abs(baseInflectionRatio) > 6.71f) {
                    continue;
                }
                const float spurField = static_cast<float>(
                    evaluateOutcropSpurCompetenceField(fabricBasis, cellUnitDirections[center], planetRadiusMeters));
                const float inflectionRatio = baseInflectionRatio + 0.38f * spurField;
                const float inflectionSquared = inflectionRatio * inflectionRatio;
                if (!(inflectionSquared < 40.0f)) {
                    continue;
                }

                const float competence = std::clamp(tileInOut.caprockCompetence[center], 0.15f, 1.0f);
                const float exposureGate =
                    1.0f / (1.0f + 0.55f * std::max(tileInOut.granularThicknessMeters[center], 0.0f));
                const float cohesionScale =
                    hasCohesionGrid ? std::clamp(rockCohesionPascals[center] / referenceCohesionPascals, 0.55f, 1.45f)
                                    : 1.0f;
                float conjugateAlignmentBoost = 1.0f;
                if (hasPrincipalAxes) {
                    const float axisU = tileInOut.principalAxisU[center];
                    const float axisV = tileInOut.principalAxisV[center];
                    const float strikeU = -axisV;
                    const float strikeV = axisU;
                    const float plusU = conjugateCosineFloat * axisU + conjugateSineFloat * strikeU;
                    const float plusV = conjugateCosineFloat * axisV + conjugateSineFloat * strikeV;
                    const float minusU = conjugateCosineFloat * axisU - conjugateSineFloat * strikeU;
                    const float minusV = conjugateCosineFloat * axisV - conjugateSineFloat * strikeV;
                    const float dotPlus = unitU * plusU + unitV * plusV;
                    const float dotMinus = unitU * minusU + unitV * minusV;
                    const float alignment = std::max(dotPlus * dotPlus, dotMinus * dotMinus);
                    conjugateAlignmentBoost = 1.0f + 0.24f * tileInOut.principalAnisotropy[center] * alignment;
                }

                const float halfStepMeters =
                    std::min(16.5f * slopeGate * ceilingGate * damageGate * craterSuppression * dryGate * exposureGate *
                                 (0.45f + 0.55f * competence) * (0.76f + 0.30f * cohesionScale) *
                                 conjugateAlignmentBoost * (1.0f + 0.22f * spurField),
                             0.55f * scarpHalfWidthMeters);
                const float fluxMagnitude = halfStepMeters * scarpHalfWidthMeters * squareRootOfEulerFloat *
                                            std::exp(-0.5f * inflectionSquared);
                fluxSquareMetersU[center] = fluxMagnitude * unitU;
                fluxSquareMetersV[center] = fluxMagnitude * unitV;
            }
        }
    });

    // Pass 2 (stencil radius 1): strictly antisymmetric staggered-face finite-volume divergence conserving solid mass.
    std::vector<float> faceFluxEastCubicMeters(totalCells, 0.0f);
    std::vector<float> faceFluxSouthCubicMeters(totalCells, 0.0f);
    runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            const bool hasSouthNeighbor = (row + 1U) < sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                if (column + 1U < sideCells) {
                    const std::size_t east = center + 1U;
                    const float averageFluxU = 0.5f * (fluxSquareMetersU[center] + fluxSquareMetersU[east]);
                    const float faceLengthV = 0.5f * (cellSpacingMetersV[center] + cellSpacingMetersV[east]);
                    faceFluxEastCubicMeters[center] = averageFluxU * faceLengthV;
                }
                if (hasSouthNeighbor) {
                    const std::size_t south = center + sideCells;
                    const float averageFluxV = 0.5f * (fluxSquareMetersV[center] + fluxSquareMetersV[south]);
                    const float faceLengthU = 0.5f * (cellSpacingMetersU[center] + cellSpacingMetersU[south]);
                    faceFluxSouthCubicMeters[center] = averageFluxV * faceLengthU;
                }
            }
        }
    });

    runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            if (row == 0U || row + 1U == sideCells) {
                continue;
            }
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 1U; column + 1U < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                const float netVolumeCubicMeters =
                    (faceFluxEastCubicMeters[center - 1U] - faceFluxEastCubicMeters[center]) +
                    (faceFluxSouthCubicMeters[center - sideCells] - faceFluxSouthCubicMeters[center]);
                if (netVolumeCubicMeters == 0.0f) {
                    continue;
                }
                const float deltaMeters = netVolumeCubicMeters / std::max(cellAreaSquareMeters[center], 1.0f);
                tileInOut.intactElevationMeters[center] += deltaMeters;
                tileInOut.elevationMeters[center] += deltaMeters;
                if (deltaMeters < 0.0f) {
                    tileInOut.exhumationDepthMeters[center] += -deltaMeters;
                }
                const float damageBoost = std::clamp(std::abs(deltaMeters) / 28.0f, 0.0f, 0.35f);
                tileInOut.rockDamage[center] = std::clamp(
                    tileInOut.rockDamage[center] + (1.0f - tileInOut.rockDamage[center]) * damageBoost, 0.0f, 1.0f);
            }
        }
    });
}

} // namespace derivean::engine::regionalCrustCascade
