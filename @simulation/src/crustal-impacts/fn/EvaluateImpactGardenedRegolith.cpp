#include "crustal-impacts/fn/EvaluateImpactGardenedRegolith.hpp"

#include "crustal-impacts/fn/CubeSphereTileProjection.hpp"
#include "crustal-impacts/fn/GardenedRegolithInternal.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {

// Evaluates fluence-gated, material-bound, strictly zero-mean impact-gardened regolith in one single pass, returning
// BOTH the full unflooded regolith (identical to activeFloodCount == 0 on every homogeneous and mixed-generation
// triangle) AND the chronologically post-flood cohort (sitting atop solidified flood basins). When
// floodBurialDepthMeters <= 0, totalEvaluationOut and postFloodEvaluationOut are identical with zero extra work.
void evaluateChronologicalImpactGardenedRegolithAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, double floodBurialDepthMeters, GardenedRegolithEvaluation& totalEvaluationOut,
    GardenedRegolithEvaluation& postFloodEvaluationOut, const std::array<std::uint32_t, 3U>* preLocatedVertices,
    const std::array<double, 3U>* preLocatedWeights, bool elevationOnly) noexcept {
    totalEvaluationOut = GardenedRegolithEvaluation{};
    postFloodEvaluationOut = GardenedRegolithEvaluation{};
    if (nearestCellIndex >= spatialIndex.cellMaximumOneRingFluence.size() ||
        !(spatialIndex.cellMaximumOneRingFluence[nearestCellIndex] > 0.0F) ||
        !(spatialIndex.planetRadiusMeters > 0.0) ||
        catalog.cellImpactFluencePerSquareKilometer.size() != surfaceGrid.totalCellCount) {
        return;
    }

    std::array<std::uint32_t, 3U> vertexCells{};
    std::array<double, 3U> vertexWeights{};
    if (preLocatedVertices != nullptr && preLocatedWeights != nullptr) {
        vertexCells = *preLocatedVertices;
        vertexWeights = *preLocatedWeights;
    } else {
        locateEnclosingDelaunayTriangleFast(surfaceGrid, unitDirection, nearestCellIndex, vertexCells, vertexWeights);
    }

    vertexWeights = canonicalizeDelaunayBarycentricWeights(vertexWeights);

    const bool splitChronology = floodBurialDepthMeters > 0.0;
    const bool useMaterialCoherence = spatialIndex.hasAnyMaterialOriginDrift &&
                                      spatialIndex.cellMaterialRigidCoherence.size() == surfaceGrid.totalCellCount;
    std::array<std::uint32_t, 3U> uniqueGenerations{};
    std::array<double, 3U> totalGenerationStrengths{};
    std::array<double, 3U> postFloodStrengths{};
    std::array<double, 3U> totalMaterialStrengths{};
    std::array<double, 3U> postFloodMaterialStrengths{};
    std::uint32_t activeGenerationCount = 0U;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = vertexCells[corner];
        const double totalVertexStrength = cellIndex < spatialIndex.cellGardenedRegolithStrength.size()
                                               ? spatialIndex.cellGardenedRegolithStrength[cellIndex]
                                               : detail::computeVertexGardenedRegolithStrength(catalog, cellIndex);
        if (!(totalVertexStrength > 0.0)) {
            continue;
        }
        const double postVertexStrength =
            splitChronology ? std::min(totalVertexStrength, detail::computeVertexPostFloodGardenedRegolithStrength(
                                                                catalog, cellIndex, floodBurialDepthMeters))
                            : totalVertexStrength;
        const double totalContribution = vertexWeights[corner] * totalVertexStrength;
        const double postContribution = vertexWeights[corner] * postVertexStrength;
        if (!(totalContribution > 0.0)) {
            continue;
        }
        const double vertexCoherence = useMaterialCoherence ? spatialIndex.cellMaterialRigidCoherence[cellIndex] : 1.0;
        const double totalMaterialContribution = totalContribution * vertexCoherence;
        const double postMaterialContribution = postContribution * vertexCoherence;
        const std::uint32_t generationIdentifier = readCellSurfaceGenerationId(catalog, cellIndex);
        std::uint32_t matchedSlot = activeGenerationCount;
        for (std::uint32_t slot = 0U; slot < activeGenerationCount; ++slot) {
            if (uniqueGenerations[slot] == generationIdentifier) {
                matchedSlot = slot;
                break;
            }
        }
        if (matchedSlot == activeGenerationCount) {
            uniqueGenerations[activeGenerationCount] = generationIdentifier;
            totalGenerationStrengths[activeGenerationCount] = totalContribution;
            postFloodStrengths[activeGenerationCount] = postContribution;
            totalMaterialStrengths[activeGenerationCount] = totalMaterialContribution;
            postFloodMaterialStrengths[activeGenerationCount] = postMaterialContribution;
            ++activeGenerationCount;
        } else {
            totalGenerationStrengths[matchedSlot] += totalContribution;
            postFloodStrengths[matchedSlot] += postContribution;
            totalMaterialStrengths[matchedSlot] += totalMaterialContribution;
            postFloodMaterialStrengths[matchedSlot] += postMaterialContribution;
        }
    }

    const auto accumulateScaled = [elevationOnly](const GardenedRegolithEvaluation& unitEvaluation, double strength,
                                                  GardenedRegolithEvaluation& destination) noexcept {
        if (!(strength > 0.0)) {
            return;
        }
        destination.elevationDeltaMeters += unitEvaluation.elevationDeltaMeters * strength;
        if (!elevationOnly) {
            destination.boulderCoverage =
                std::max(destination.boulderCoverage, std::clamp(unitEvaluation.boulderCoverage * strength, 0.0, 1.0));
            destination.ejectaRayIntensity = std::max(
                destination.ejectaRayIntensity, std::clamp(unitEvaluation.ejectaRayIntensity * strength, 0.0, 0.55));
            destination.brecciaDamageBoost = std::max(
                destination.brecciaDamageBoost, std::clamp(unitEvaluation.brecciaDamageBoost * strength, 0.0, 0.55));
            destination.roughnessVariation =
                std::clamp(destination.roughnessVariation + unitEvaluation.roughnessVariation * strength, -1.0, 1.0);
        }
    };

    const auto evaluateAndAccumulateDirection = [&](const core::Vector3Double& sampleDirection,
                                                    std::uint64_t generationSeed, double totalBranchStrength,
                                                    double postBranchStrength) noexcept {
        GardenedRegolithEvaluation unitEvaluation = detail::evaluateGardenedRegolithChurnNoise(
            sampleDirection, spatialIndex.planetRadiusMeters, generationSeed, elevationOnly);
        const CubeSphereFaceCoordinate faceCoordinate = projectUnitDirectionToCubeSphereFace(sampleDirection);
        detail::accumulateGardenedRegolithMicroFeatures(
            faceCoordinate, spatialIndex.planetRadiusMeters, generationSeed, spatialIndex.broadRegolithGridResolution,
            spatialIndex.broadRegolithCellWidthMeters, spatialIndex.fineRegolithGridResolution,
            spatialIndex.fineRegolithCellWidthMeters, elevationOnly, unitEvaluation);
        accumulateScaled(unitEvaluation, totalBranchStrength, totalEvaluationOut);
        if (splitChronology) {
            accumulateScaled(unitEvaluation, postBranchStrength, postFloodEvaluationOut);
        }
    };

    for (std::uint32_t slot = 0U; slot < activeGenerationCount; ++slot) {
        const double totalSlotStrength = std::clamp(totalGenerationStrengths[slot], 0.0, 1.0);
        const double postSlotStrength = std::clamp(postFloodStrengths[slot], 0.0, totalSlotStrength);
        if (!(totalSlotStrength > 0.0)) {
            continue;
        }
        const std::uint32_t generationIdentifier = uniqueGenerations[slot];
        const std::uint64_t generationSeed = catalog.bombardmentSeed ^ 0xD1B54A32D192ED03ULL ^
                                             (static_cast<std::uint64_t>(generationIdentifier) * 0xBF58476D1CE4E5B9ULL);
        const double materialTotalStrength = std::clamp(totalMaterialStrengths[slot], 0.0, totalSlotStrength);
        const double worldTotalStrength = std::clamp(totalSlotStrength - materialTotalStrength, 0.0, totalSlotStrength);
        const double materialPostStrength =
            splitChronology
                ? std::clamp(postFloodMaterialStrengths[slot], 0.0, std::min(postSlotStrength, materialTotalStrength))
                : materialTotalStrength;
        const double worldPostStrength =
            splitChronology ? std::clamp(postSlotStrength - materialPostStrength, 0.0, worldTotalStrength)
                            : worldTotalStrength;

        if (materialTotalStrength > 0.0) {
            const core::Vector3Double materialDirection = evaluateWorldToMaterialDirectionForCanonicalTriangle(
                surfaceGrid, catalog, unitDirection, nearestCellIndex, generationIdentifier,
                spatialIndex.hasAnyMaterialOriginDrift, &spatialIndex.cellMaterialOriginUnitDirections, vertexCells,
                vertexWeights);
            evaluateAndAccumulateDirection(materialDirection, generationSeed, materialTotalStrength,
                                           materialPostStrength);
        }
        if (worldTotalStrength > 0.0) {
            evaluateAndAccumulateDirection(unitDirection, generationSeed, worldTotalStrength, worldPostStrength);
        }
    }
    if (!splitChronology) {
        postFloodEvaluationOut = totalEvaluationOut;
    }
}

// Evaluates fluence-gated, material-bound, strictly zero-mean impact-gardened regolith roughness and sub-40 m
// micro-craters / field boulders. Moves rigidly with drifting plates and returns exact zero when local fluence == 0.
GardenedRegolithEvaluation evaluateImpactGardenedRegolithAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, const std::array<std::uint32_t, 3U>* preLocatedVertices,
    const std::array<double, 3U>* preLocatedWeights, bool elevationOnly) noexcept {
    GardenedRegolithEvaluation unusedPreFlood{};
    GardenedRegolithEvaluation totalEvaluation{};
    evaluateChronologicalImpactGardenedRegolithAtDirection(surfaceGrid, catalog, spatialIndex, unitDirection,
                                                           nearestCellIndex, 0.0, unusedPreFlood, totalEvaluation,
                                                           preLocatedVertices, preLocatedWeights, elevationOnly);
    return totalEvaluation;
}

} // namespace derivean::simulation::crustalImpacts
