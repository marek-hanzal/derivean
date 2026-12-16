#include "regional-crust-cascade/fn/ApplyStageABrittleShearLocalization.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateVoronoiCellStressFrame.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr std::uint32_t sideCellsConstant = regionalTileTotalSideCells;
constexpr std::size_t totalCellsConstant = regionalTileTotalCellCount;

template <typename Body> void runBrittleRowBands(std::uint32_t rowCount, core::WorkQueue* workQueue, Body&& body) {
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

[[nodiscard]] inline float evaluateConvergentThrustFlux(float phaseRadians, float asymmetryPolarity) noexcept {
    constexpr float thrustSkewParameter = 0.64f;
    constexpr float thrustNormalization = 1.0f - thrustSkewParameter * thrustSkewParameter;
    constexpr float onePlusSkewSquared = 1.0f + thrustSkewParameter * thrustSkewParameter;
    constexpr float twoSkew = 2.0f * thrustSkewParameter;
    const float cosinePhase = std::cos(phaseRadians);
    const float sinePhase = std::sin(phaseRadians);
    const float asymmetricFlux =
        -asymmetryPolarity * thrustNormalization * std::log(onePlusSkewSquared - twoSkew * cosinePhase) / twoSkew;
    const float symmetricFlux = -sinePhase / std::sqrt(1.0f + 2.4f * sinePhase * sinePhase);
    return asymmetricFlux + (1.0f - asymmetryPolarity * asymmetryPolarity) * symmetricFlux;
}

[[nodiscard]] inline float evaluateExtensionalGrabenFlux(float phaseRadians) noexcept {
    constexpr float grabenWallSharpness = 0.91f;
    constexpr float inverseSharpness = 1.0f / grabenWallSharpness;
    return -inverseSharpness * std::asin(grabenWallSharpness * std::sin(phaseRadians));
}

[[nodiscard]] inline float evaluateConjugateShearFlux(float phaseRadians) noexcept {
    const float sinePhase = std::sin(phaseRadians);
    return -sinePhase / std::sqrt(1.0f + 3.0f * sinePhase * sinePhase);
}

struct CompactBrittleCellKernel {
    glm::vec3 unitDirection{1.0f, 0.0f, 0.0f};
    glm::vec3 principalNormalUnit{0.0f, 1.0f, 0.0f};
    glm::vec3 principalStrikeUnit{0.0f, 0.0f, 1.0f};
    glm::vec3 conjugatePlusNormalUnit{0.0f, 1.0f, 0.0f};
    glm::vec3 conjugateMinusNormalUnit{0.0f, 1.0f, 0.0f};
    float compressionWeight = 0.5f;
    float extensionWeight = 0.5f;
    float asymmetryPolarity = 0.0f;
    float conjugateWeight = 0.0f;
    float wavenumber = 0.0f;
    float fluxScaleSquareMeters = 0.0f;
    bool active = false;
};

} // namespace

void applyStageABrittleShearLocalization(const RegionalCrustSourceView& sourceView,
                                         std::span<const core::Vector3Double> cellUnitDirections,
                                         std::span<const std::uint32_t> touchedVoronoiCells,
                                         const StageAKinematicFields& kinematic, RegionalCrustTile& tileInOut,
                                         core::WorkQueue* workQueue) {
    if (sourceView.surfaceGrid == nullptr || touchedVoronoiCells.empty() ||
        cellUnitDirections.size() != totalCellsConstant || tileInOut.elevationMeters.size() != totalCellsConstant) {
        return;
    }

    const auto& surfaceGrid = *sourceView.surfaceGrid;
    const auto candidateCells = collectExpandedVoronoiNeighborhood(surfaceGrid, touchedVoronoiCells);
    if (candidateCells.empty()) {
        return;
    }

    const simulation::crustalSurface::SpeciesPropertyLookup ownedSpeciesLookup =
        sourceView.speciesLookup != nullptr ? *sourceView.speciesLookup
                                            : simulation::crustalSurface::buildSpeciesPropertyLookup(
                                                  simulation::thermodynamics::defaultComponentLaws());

    std::vector<CompactBrittleCellKernel> kernels;
    kernels.reserve(candidateCells.size());
    bool anyActiveBrittleCell = false;
    for (const std::uint32_t candidateIndex : candidateCells) {
        const auto frame = evaluateVoronoiCellIntrinsicStressFrame(sourceView, ownedSpeciesLookup, candidateIndex);
        const bool isActive = frame.targetHalfReliefMeters > 1.0e-3;
        anyActiveBrittleCell = anyActiveBrittleCell || isActive;
        const double wavenumber = (2.0 * std::numbers::pi) / frame.faultSpacingMeters;
        kernels.push_back(CompactBrittleCellKernel{
            .unitDirection = toFloatVector3(frame.unitDirection),
            .principalNormalUnit = toFloatVector3(frame.principalNormalUnit),
            .principalStrikeUnit = toFloatVector3(frame.principalStrikeUnit),
            .conjugatePlusNormalUnit = toFloatVector3(frame.conjugatePlusNormalUnit),
            .conjugateMinusNormalUnit = toFloatVector3(frame.conjugateMinusNormalUnit),
            .compressionWeight = static_cast<float>(0.5 * (1.0 + frame.smoothConvergence)),
            .extensionWeight = static_cast<float>(0.5 * (1.0 - frame.smoothConvergence)),
            .asymmetryPolarity = static_cast<float>(frame.asymmetryPolarity),
            .conjugateWeight = static_cast<float>((0.16 + 0.50 * frame.smoothShear) * 0.42),
            .wavenumber = static_cast<float>(wavenumber),
            .fluxScaleSquareMeters = static_cast<float>(frame.targetHalfReliefMeters / wavenumber),
            .active = isActive,
        });
    }
    if (!anyActiveBrittleCell) {
        return;
    }

    const double radiusMeters = std::max(sourceView.planetRadiusMeters, 1'000.0);
    const double cellSpacingMeters =
        sourceView.characteristicCellSpacingMeters > 1'000.0
            ? sourceView.characteristicCellSpacingMeters
            : radiusMeters *
                  std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(std::max(surfaceGrid.totalCellCount, 1U)));
    const double blendRadiusMeters = 1.45 * cellSpacingMeters;
    const float radiusFloat = static_cast<float>(radiusMeters);
    const float inverseBlendRadiusSquared = static_cast<float>(1.0 / (blendRadiusMeters * blendRadiusMeters));
    const double blendRatio = std::min(blendRadiusMeters / radiusMeters, 1.4);
    const float minimumDotProduct = static_cast<float>(1.0 - 0.52 * blendRatio * blendRatio);

    std::vector<glm::vec3> brittleFluxVectors(totalCellsConstant, glm::vec3{0.0f});
    runBrittleRowBands(sideCellsConstant, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCellsConstant;
            for (std::uint32_t column = 0U; column < sideCellsConstant; ++column) {
                const std::size_t cellIndex = rowOffset + column;
                const auto& rawPoint = cellUnitDirections[cellIndex];
                const glm::vec3 pointDirection{static_cast<float>(rawPoint.coordinateX),
                                               static_cast<float>(rawPoint.coordinateY),
                                               static_cast<float>(rawPoint.coordinateZ)};
                float totalWeight = 0.0f;
                glm::vec3 weightedFlux{0.0f};

                for (const auto& kernel : kernels) {
                    const float dotProduct = pointDirection.x * kernel.unitDirection.x +
                                             pointDirection.y * kernel.unitDirection.y +
                                             pointDirection.z * kernel.unitDirection.z;
                    if (dotProduct < minimumDotProduct) {
                        continue;
                    }
                    const glm::vec3 chordMeters = (pointDirection - kernel.unitDirection) * radiusFloat;
                    const float distanceSquared =
                        chordMeters.x * chordMeters.x + chordMeters.y * chordMeters.y + chordMeters.z * chordMeters.z;
                    const float normalizedRadiusSquared = distanceSquared * inverseBlendRadiusSquared;
                    if (!(normalizedRadiusSquared < 1.0f)) {
                        continue;
                    }
                    const float compactEnvelope = 1.0f - normalizedRadiusSquared;
                    const float envelopeSquared = compactEnvelope * compactEnvelope;
                    const float blendWeight = envelopeSquared * envelopeSquared;
                    totalWeight += blendWeight;
                    if (!kernel.active) {
                        continue;
                    }

                    const float acrossStrikeMeters = chordMeters.x * kernel.principalNormalUnit.x +
                                                     chordMeters.y * kernel.principalNormalUnit.y +
                                                     chordMeters.z * kernel.principalNormalUnit.z;
                    const float alongStrikeMeters = chordMeters.x * kernel.principalStrikeUnit.x +
                                                    chordMeters.y * kernel.principalStrikeUnit.y +
                                                    chordMeters.z * kernel.principalStrikeUnit.z;
                    const float primaryPhase = kernel.wavenumber * acrossStrikeMeters +
                                               0.28f * std::sin(0.37f * kernel.wavenumber * alongStrikeMeters);
                    const float primaryFluxScalar =
                        kernel.compressionWeight *
                            evaluateConvergentThrustFlux(primaryPhase, kernel.asymmetryPolarity) +
                        kernel.extensionWeight * evaluateExtensionalGrabenFlux(primaryPhase);

                    const float conjugateWavenumber = 1.15f * kernel.wavenumber;
                    const float plusDot = chordMeters.x * kernel.conjugatePlusNormalUnit.x +
                                          chordMeters.y * kernel.conjugatePlusNormalUnit.y +
                                          chordMeters.z * kernel.conjugatePlusNormalUnit.z;
                    const float minusDot = chordMeters.x * kernel.conjugateMinusNormalUnit.x +
                                           chordMeters.y * kernel.conjugateMinusNormalUnit.y +
                                           chordMeters.z * kernel.conjugateMinusNormalUnit.z;
                    const float plusFluxScalar =
                        kernel.conjugateWeight * evaluateConjugateShearFlux(conjugateWavenumber * plusDot);
                    const float minusFluxScalar =
                        kernel.conjugateWeight * evaluateConjugateShearFlux(conjugateWavenumber * minusDot);

                    const glm::vec3 cellFlux =
                        kernel.fluxScaleSquareMeters * (primaryFluxScalar * kernel.principalNormalUnit +
                                                        plusFluxScalar * kernel.conjugatePlusNormalUnit +
                                                        minusFluxScalar * kernel.conjugateMinusNormalUnit);
                    weightedFlux += blendWeight * cellFlux;
                }

                if (totalWeight > 1.0e-12f) {
                    brittleFluxVectors[cellIndex] = weightedFlux * (1.0f / totalWeight);
                }
            }
        }
    });

    std::vector<float> deltaElevationMeters;
    applyConservativeVectorFluxDivergence(sideCellsConstant, kinematic.spacingU, kinematic.spacingV, kinematic.cellArea,
                                          kinematic.tangentUnitU, kinematic.tangentUnitV, brittleFluxVectors, false,
                                          tileInOut.elevationMeters, deltaElevationMeters, workQueue);

    // Focus brittle shear damage along newly sharpened fault scarps & expose stratigraphic rock strata on cliff walls.
    runBrittleRowBands(sideCellsConstant, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCellsConstant;
            for (std::uint32_t column = 0U; column < sideCellsConstant; ++column) {
                const std::size_t center = rowOffset + column;
                const float deltaThrow = deltaElevationMeters[center];
                const float horizonCut =
                    std::max(0.0f, kinematic.horizonElevationMeters[center] - tileInOut.elevationMeters[center]);
                float exhumation =
                    std::max({tileInOut.exhumationDepthMeters[center], horizonCut, std::max(0.0f, -deltaThrow)});
                if (row > 0U && row + 1U < sideCellsConstant && column > 0U && column + 1U < sideCellsConstant) {
                    const float slopeU =
                        0.5f * (tileInOut.elevationMeters[center + 1U] - tileInOut.elevationMeters[center - 1U]) /
                        std::max(kinematic.spacingU[center], 1.0f);
                    const float slopeV = 0.5f *
                                         (tileInOut.elevationMeters[center + sideCellsConstant] -
                                          tileInOut.elevationMeters[center - sideCellsConstant]) /
                                         std::max(kinematic.spacingV[center], 1.0f);
                    const float scarpFactor = std::clamp((std::hypot(slopeU, slopeV) - 0.20f) / 0.55f, 0.0f, 1.0f);
                    if (scarpFactor > 0.0f) {
                        const float currentDamage = tileInOut.rockDamage[center];
                        tileInOut.rockDamage[center] =
                            std::clamp(currentDamage + (1.0f - currentDamage) * 0.42f * scarpFactor, 0.0f, 1.0f);
                        exhumation = std::max(exhumation, 0.85f * std::abs(deltaThrow) * scarpFactor);
                    }
                }
                tileInOut.exhumationDepthMeters[center] = exhumation;
            }
        }
    });
}

} // namespace derivean::engine::regionalCrustCascade
