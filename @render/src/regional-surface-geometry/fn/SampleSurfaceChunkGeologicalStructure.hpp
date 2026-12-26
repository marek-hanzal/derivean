#pragma once

#include "math/fn/Smoothstep.hpp"
#include "regional-surface-geometry/fn/PackSurfaceChunkGeologicalStructure.hpp"
#include "regional-surface-geometry/fn/PackSurfaceChunkLayerCover.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <numbers>

namespace derivean::render::world {

[[nodiscard]] inline std::uint8_t classifyChunkCenterLithologyFamily(
    const engine::surfaceExplorer::SurfaceProcessPointSample& process, double sedimentaryWeight, double columnarWeight,
    double evaporiteWeight) noexcept {
    using namespace engine::surfaceExplorer;
    if (evaporiteWeight >= 0.35) {
        return surfaceLithologyFamilyEvaporite;
    }
    if (sedimentaryWeight >= 0.35) {
        const double carbonateMeters = std::max<double>(0.0, process.carbonateThicknessMeters);
        const double coarseMeters = std::max<double>(0.0, process.coarseSiliciclasticThicknessMeters);
        const double fineMeters = std::max<double>(0.0, process.fineSiliciclasticThicknessMeters);
        if (carbonateMeters >= coarseMeters && carbonateMeters >= fineMeters) {
            return surfaceLithologyFamilyLimestoneCarbonate;
        }
        return fineMeters > coarseMeters ? surfaceLithologyFamilyShaleFine : surfaceLithologyFamilySandstoneSedimentary;
    }
    if (columnarWeight >= 0.35 || process.felsicSilicateFraction < 0.40f) {
        return surfaceLithologyFamilyBasaltMafic;
    }
    return surfaceLithologyFamilyGraniteFelsic;
}

// Evaluates chunk-center chart-space geological strike and the 4 physical rock micro-fabric weights into Word 1.
[[nodiscard]] inline glm::vec4 buildSurfaceChunkGeologicalStructureWord(
    glm::vec4 chunk, const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, std::uint32_t& hintTriangleIndex,
    const SurfaceChunkLayerSummary* layerSummary = nullptr) noexcept {
    if (!planetary.processFields.valid || !planetary.grid || !(radiusMeters > 0.0)) {
        return neutralPackedGeologicalStructureWord();
    }
    const glm::dvec2 slope = (glm::dvec2{chunk.x, chunk.y} + 0.5 * static_cast<double>(chunk.z)) / radiusMeters;
    const glm::dvec3 radialUpChart = glm::normalize(glm::dvec3{slope.x, 1.0, slope.y});
    const glm::dvec3 centerDirection =
        glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(explorer, radialUpChart));
    const auto location = ::derivean::world::voronoiSphere::locateDelaunayBarycentricWithHint(
        *planetary.grid, {centerDirection.x, centerDirection.y, centerDirection.z}, hintTriangleIndex);
    hintTriangleIndex = location.triangleIndex;
    const auto process = engine::surfaceExplorer::interpolateSurfaceProcessPoint(
        planetary.processFields, planetary.cellPlasticDamages, location.vertexCellIndices, location.barycentricWeights,
        true, planetary.grid->cellDirections, &centerDirection);

    glm::dvec3 geographicEast{}, geographicNorth{};
    engine::surfaceExplorer::detail::computeSphericalEastNorthAxes(centerDirection, geographicEast, geographicNorth);
    const glm::dvec3 worldStrike = static_cast<double>(process.principalStrikeEast) * geographicEast +
                                   static_cast<double>(process.principalStrikeNorth) * geographicNorth;
    const glm::dvec3 eastLocalChart = glm::normalize(glm::dvec3{1.0, 0.0, 0.0} - radialUpChart * radialUpChart.x);
    const glm::dvec3 eastWorld = engine::surfaceExplorer::surfaceDirectionToWorld(explorer, eastLocalChart);
    const glm::dvec3 southWorld = engine::surfaceExplorer::surfaceDirectionToWorld(
        explorer, glm::normalize(glm::cross(eastLocalChart, radialUpChart)));

    const double coverMeters = std::max<double>(0.0, process.coarseSiliciclasticThicknessMeters) +
                               std::max<double>(0.0, process.fineSiliciclasticThicknessMeters) +
                               std::max<double>(0.0, process.carbonateThicknessMeters);
    const double sedimentary = simulation::math::evaluateSmoothStep(20.0, 180.0, coverMeters) *
                               (0.30 + 0.70 * std::clamp<double>(process.sedimentLithificationFraction, 0.0, 1.0));
    const double mafic = 1.0 - simulation::math::evaluateSmoothStep(0.15, 0.50, process.felsicSilicateFraction);
    const double columnar = std::clamp(mafic * std::max(0.45 + 0.55 * static_cast<double>(process.basaltFreshness),
                                                        simulation::math::evaluateSmoothStep(
                                                            50.0, 500.0, process.maficVolcanicEdificeThicknessMeters)),
                                       0.0, 1.0) *
                            (1.0 - 0.85 * sedimentary);
    const double metamorphic =
        simulation::math::evaluateSmoothStep(0.30, 0.75, process.felsicSilicateFraction) *
        std::max(simulation::math::evaluateSmoothStep(30'000.0, 46'000.0, process.crustalThicknessMeters),
                 simulation::math::evaluateSmoothStep(0.25, 0.75, process.brittleDamage)) *
        (1.0 - 0.80 * sedimentary);
    const double evaporite =
        simulation::math::evaluateSmoothStep(0.2, 4.0, std::max<double>(0.0, process.evaporiteThicknessMeters));
    const double dipRadians = std::clamp(
        std::atan(std::max<double>(0.0, process.macroSlopeMagnitude)) +
            0.35 * std::clamp<double>(process.brittleDamage, 0.0, 1.0) +
            0.25 * simulation::math::evaluateSmoothStep(0.0, 1.0e-15, std::abs(process.signedConvergencePerSecond)),
        0.0, 0.5 * std::numbers::pi);
    const std::uint8_t resolvedLithologyFamily =
        layerSummary != nullptr ? layerSummary->dominantLithologyFamily
                                : classifyChunkCenterLithologyFamily(process, sedimentary, columnar, evaporite);
    const float resolvedGlacialBlueIceShare = layerSummary != nullptr
                                                  ? layerSummary->averageGlacialBlueIceShare
                                                  : std::clamp(process.equilibriumGlacierFraction, 0.0f, 1.0f);
    const std::uint8_t resolvedSoilRegime = layerSummary != nullptr ? layerSummary->dominantSoilRegime : 0U;
    const bool resolvedLayeredSurfaceEnabled = layerSummary != nullptr ? layerSummary->layeredSurfaceEnabled : true;
    const bool resolvedRockRoofVegetationEnabled = layerSummary != nullptr
                                                       ? layerSummary->rockRoofVegetationEnabled
                                                       : (process.vegetationBiomassKilogramsPerSquareMeter > 0.05f);
    return packSurfaceChunkGeologicalStructureWord({
        .strikeEastSouthChart = {static_cast<float>(glm::dot(worldStrike, eastWorld)),
                                 static_cast<float>(glm::dot(worldStrike, southWorld))},
        .sedimentaryBeddingWeight = static_cast<float>(sedimentary),
        .columnarBasaltWeight = static_cast<float>(columnar),
        .metamorphicFoliationWeight = static_cast<float>(metamorphic),
        .evaporitePolygonsWeight = static_cast<float>(evaporite),
        .strikeCoherence = std::clamp(process.principalStrikeCoherence, 0.0f, 1.0f),
        .beddingDipRadians = static_cast<float>(dipRadians),
        .dominantLithologyFamily = resolvedLithologyFamily,
        .glacialBlueIceShare = resolvedGlacialBlueIceShare,
        .soilRegime = resolvedSoilRegime,
        .layeredSurfaceEnabled = resolvedLayeredSurfaceEnabled,
        .rockRoofVegetationEnabled = resolvedRockRoofVegetationEnabled,
    });
}

} // namespace derivean::render::world
