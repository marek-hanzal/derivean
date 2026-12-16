#include "regional-crust-cascade/fn/ApplyStageABrittleShearLocalization.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateCrustalFabricHeterogeneity.hpp"
#include "regional-crust-cascade/fn/EvaluateSmoothVoronoiScalarField.hpp"
#include "regional-crust-cascade/fn/EvaluateStageABrittleTectonicFlux.hpp"
#include "regional-crust-cascade/fn/FilterLocalVoronoiSamples.hpp"
#include "regional-crust-cascade/fn/RegionalTileSolverHelpers.hpp"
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

    const simulation::crustalSurface::SpeciesPropertyLookup ownedSpeciesLookup =
        sourceView.speciesLookup != nullptr ? *sourceView.speciesLookup
                                            : simulation::crustalSurface::buildSpeciesPropertyLookup(
                                                  simulation::thermodynamics::defaultComponentLaws());
    const auto sampleBuild = buildVoronoiBrittleFieldSamples(sourceView, ownedSpeciesLookup, touchedVoronoiCells);
    if (!sampleBuild.anyActiveBrittleCell || sampleBuild.samples.empty()) {
        return;
    }

    const auto& surfaceGrid = *sourceView.surfaceGrid;
    const double radiusMeters = std::max(sourceView.planetRadiusMeters, 1'000.0);
    const double cellSpacingMeters =
        sourceView.characteristicCellSpacingMeters > 1'000.0
            ? sourceView.characteristicCellSpacingMeters
            : radiusMeters *
                  std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(std::max(surfaceGrid.totalCellCount, 1U)));
    const double blendRadiusMeters = 1.42 * cellSpacingMeters;
    const double inverseBlendRadiusSquared = 1.0 / (blendRadiusMeters * blendRadiusMeters);
    const double blendRatio = std::min(blendRadiusMeters / radiusMeters, 1.4);
    const double minimumDotProduct = 1.0 - 0.52 * blendRatio * blendRatio;

    core::Vector3Double tileCenterDirection{};
    double tileBoundingChordMeters = 0.0;
    computeTileBoundingChord(cellUnitDirections, radiusMeters, tileCenterDirection, tileBoundingChordMeters);
    std::vector<VoronoiBrittleFieldSample> tileLocalSamples;
    filterVoronoiBrittleSamplesByChord(sampleBuild.samples, tileCenterDirection, radiusMeters,
                                       tileBoundingChordMeters + 1.05 * blendRadiusMeters, tileLocalSamples);
    if (tileLocalSamples.empty()) {
        return;
    }

    const CrustalFabricBasisSet fabricBasis = buildCrustalFabricBasisSet(resolveRegionalCrustFabricSeed(sourceView));

    std::vector<glm::vec3> brittleFluxVectors(totalCellsConstant, glm::vec3{0.0f});
    runRegionalTileRowBatches(sideCellsConstant, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCellsConstant;
            for (std::uint32_t column = 0U; column < sideCellsConstant; ++column) {
                const std::size_t cellIndex = rowOffset + column;
                const core::Vector3Double pointDirection = cellUnitDirections[cellIndex];
                const glm::vec3 rawTangent = kinematic.tangentUnitU[cellIndex];
                core::Vector3Double tangentBasisA{static_cast<double>(rawTangent.x), static_cast<double>(rawTangent.y),
                                                  static_cast<double>(rawTangent.z)};
                tangentBasisA = core::subtractVectors(
                    tangentBasisA,
                    core::scaleVector(pointDirection, core::computeDotProduct(tangentBasisA, pointDirection)));
                const double basisLength = core::computeVectorLength(tangentBasisA);
                if (!(basisLength > 1.0e-12)) {
                    continue;
                }
                tangentBasisA = core::scaleVector(tangentBasisA, 1.0 / basisLength);
                const core::Vector3Double tangentBasisB = core::computeCrossProduct(pointDirection, tangentBasisA);
                const auto evaluation =
                    evaluateSmoothVoronoiBrittleFields(tileLocalSamples, pointDirection, tangentBasisA, tangentBasisB,
                                                       radiusMeters, inverseBlendRadiusSquared, minimumDotProduct);
                if (!evaluation.valid) {
                    continue;
                }

                const auto fabricSample =
                    evaluateStageACrustalFabricHeterogeneity(fabricBasis, pointDirection, radiusMeters);
                const double macroFabricGradientA =
                    core::computeDotProduct(fabricSample.macroGradient3D, tangentBasisA);
                const double macroFabricGradientB =
                    core::computeDotProduct(fabricSample.macroGradient3D, tangentBasisB);
                const double relayFabricGradientA =
                    core::computeDotProduct(fabricSample.relayGradient3D, tangentBasisA);
                const double relayFabricGradientB =
                    core::computeDotProduct(fabricSample.relayGradient3D, tangentBasisB);

                const auto flux2D = evaluateStageABrittleTectonicFlux2D(
                    evaluation, fabricSample, macroFabricGradientA, macroFabricGradientB, relayFabricGradientA,
                    relayFabricGradientB, cellSpacingMeters, radiusMeters);
                const core::Vector3Double fluxVector3D =
                    core::addVectors(core::scaleVector(tangentBasisA, flux2D.fluxSquareMetersA),
                                     core::scaleVector(tangentBasisB, flux2D.fluxSquareMetersB));
                brittleFluxVectors[cellIndex] = glm::vec3{static_cast<float>(fluxVector3D.coordinateX),
                                                          static_cast<float>(fluxVector3D.coordinateY),
                                                          static_cast<float>(fluxVector3D.coordinateZ)};
            }
        }
    });

    std::vector<float> deltaElevationMeters;
    applyConservativeVectorFluxDivergence(sideCellsConstant, kinematic.spacingU, kinematic.spacingV, kinematic.cellArea,
                                          kinematic.tangentUnitU, kinematic.tangentUnitV, brittleFluxVectors, false,
                                          tileInOut.elevationMeters, deltaElevationMeters, workQueue);

    const bool hasIntactLayer = tileInOut.intactElevationMeters.size() == totalCellsConstant;
    runRegionalTileRowBatches(sideCellsConstant, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCellsConstant;
            for (std::uint32_t column = 0U; column < sideCellsConstant; ++column) {
                const std::size_t center = rowOffset + column;
                const float deltaThrow = deltaElevationMeters[center];
                if (hasIntactLayer) {
                    tileInOut.intactElevationMeters[center] += deltaThrow;
                }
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
                    const float scarpFactor = std::clamp((std::hypot(slopeU, slopeV) - 0.16f) / 0.45f, 0.0f, 1.0f);
                    if (scarpFactor > 0.0f) {
                        const float currentDamage = tileInOut.rockDamage[center];
                        tileInOut.rockDamage[center] =
                            std::clamp(currentDamage + (1.0f - currentDamage) * 0.52f * scarpFactor, 0.0f, 1.0f);
                        exhumation = std::max(exhumation, 0.90f * std::abs(deltaThrow) * scarpFactor);
                    }
                }
                tileInOut.exhumationDepthMeters[center] = exhumation;
            }
        }
    });
}

} // namespace derivean::engine::regionalCrustCascade
