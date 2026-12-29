#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "three-band-terrain/fn/BuildAuthoritativeShellHorizons.hpp"
#include "three-band-terrain/fn/BuildBandBMeshletTile.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>

namespace derivean::application::test {

// Verifies [P1]-1 (planet-anchored dipping stratigraphy shared seamlessly across adjacent Band B tiles with distinct
// elevation spans and matching Band A at 3,072 m, physics-derived JointCleavageTensor, and zero horizontal terraces on
// unstratified massive crystalline terrain) and [P1]-2 (Band B downward sealing perimeter skirts).
[[nodiscard]] inline bool verifyAuthoritativeBandBStratigraphyAndSkirts(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& baseRelief,
    double planetRadiusMeters) {
    using namespace engine::surfaceExplorer;
    using namespace render::world;

    auto dippingPlanetary = std::make_shared<PlanetarySurfaceRelief>(*baseRelief.planetaryCells);
    const std::size_t cellCount = dippingPlanetary->grid->totalCellCount;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = dippingPlanetary->grid->cellDirections[cellIndex];
        const glm::dvec3 unit{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        const double eastMeters = glm::dot(unit, explorer.east) * planetRadiusMeters;
        const double dippingMacroMeters = 180.0 + 0.06 * eastMeters;
        dippingPlanetary->cellElevationsMeters[cellIndex] = dippingMacroMeters;
        dippingPlanetary->cellColumns[cellIndex] = makeSurfaceVoxelColumn(dippingMacroMeters);
        dippingPlanetary->cellSlopeMagnitudes[cellIndex] = 0.80f;
    }
    dippingPlanetary->processFields.cellTopographicReliefSlope = dippingPlanetary->cellSlopeMagnitudes;
    refreshPlanetarySurfaceReliefBounds(*dippingPlanetary);

    SurfaceRelief dippingRelief = baseRelief;
    dippingRelief.planetaryCells = dippingPlanetary;
    // Adjacent tiles [8192..12288] and [12288..16384] straddle the steep (14,000 m, 0) crater walls on the 0.06 east
    // dipping macro plane so both have steep bare bedrock exposure and distinct local [minElev, maxElev] spans.
    const BandBMeshletTileKey leftKey{{8'192, -2'048, 4'096}, 0U};
    const BandBMeshletTileKey rightKey{{12'288, -2'048, 4'096}, 0U};
    const CompiledBandBMeshletTile leftTile =
        buildBandBMeshletTile(leftKey, explorer, dippingRelief, planetRadiusMeters);
    const CompiledBandBMeshletTile rightTile =
        buildBandBMeshletTile(rightKey, explorer, dippingRelief, planetRadiusMeters);

    const auto evaluateHorizonTopAtSeam = [](const engine::breaklineMeshlets::CompiledStratigraphicShellBlock& block,
                                             std::uint32_t horizonIndex, double seamEastMeters,
                                             double seamSouthMeters) noexcept {
        const double deltaEast = seamEastMeters - static_cast<double>(block.referenceOriginAndDipGradients.x);
        const double deltaSouth = seamSouthMeters - static_cast<double>(block.referenceOriginAndDipGradients.y);
        const double horizonTopStratigraphic =
            static_cast<double>(block.horizons[horizonIndex].elevationRecessionAndCementation.y);
        return horizonTopStratigraphic - static_cast<double>(block.referenceOriginAndDipGradients.z) * deltaEast -
               static_cast<double>(block.referenceOriginAndDipGradients.w) * deltaSouth;
    };

    double maximumSeamHorizonMismatchMeters = 0.0;
    const bool bothStratifiedActive = leftTile.hasActiveShellBlock && rightTile.hasActiveShellBlock &&
                                      leftTile.stratigraphicShellBlock.horizonCount == 3U &&
                                      rightTile.stratigraphicShellBlock.horizonCount == 3U;
    if (bothStratifiedActive) {
        for (std::uint32_t horizonIndex = 0U; horizonIndex < 3U; ++horizonIndex) {
            const double leftTopMeters =
                evaluateHorizonTopAtSeam(leftTile.stratigraphicShellBlock, horizonIndex, 12'288.0, 0.0);
            const double rightTopMeters =
                evaluateHorizonTopAtSeam(rightTile.stratigraphicShellBlock, horizonIndex, 12'288.0, 0.0);
            maximumSeamHorizonMismatchMeters =
                std::max(maximumSeamHorizonMismatchMeters, std::abs(leftTopMeters - rightTopMeters));
        }
    }

    const auto bandAStack = render::world::detail::resolveAuthoritativeBandBHorizonStack(
        explorer, *dippingPlanetary, planetRadiusMeters, 3'072.0, 0.0);
    const double bandATopProjectedToSeam =
        bandAStack.macroReferenceElevationMeters + bandAStack.beddingDipGradientChart.x * (12'288.0 - 3'072.0);
    const double bandBTopAtSeam =
        bothStratifiedActive ? evaluateHorizonTopAtSeam(leftTile.stratigraphicShellBlock, 2U, 12'288.0, 0.0) : -1.0e9;
    const double bandABParityErrorMeters = std::abs(bandATopProjectedToSeam - bandBTopAtSeam);
    const bool usesPhysicsCleavage =
        std::abs(leftTile.stratigraphicShellBlock.cleavageFrame.primaryJointNormalAndSpacingMeters.w - 18.0f) > 0.25f ||
        std::abs(leftTile.stratigraphicShellBlock.cleavageFrame.primaryJointNormalAndSpacingMeters.x - 0.8660254f) >
            0.05f;

    // Unstratified massive crystalline gate: zero sedimentary constituents must emit horizonCount == 0 (zero stripes).
    auto crystallinePlanetary = std::make_shared<PlanetarySurfaceRelief>(*dippingPlanetary);
    crystallinePlanetary->processFields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, 0.0f);
    crystallinePlanetary->processFields.cellFineSiliciclasticThicknessMeters.assign(cellCount, 0.0f);
    crystallinePlanetary->processFields.cellCarbonateThicknessMeters.assign(cellCount, 0.0f);
    crystallinePlanetary->processFields.cellEvaporiteThicknessMeters.assign(cellCount, 0.0f);
    SurfaceRelief crystallineRelief = dippingRelief;
    crystallineRelief.planetaryCells = crystallinePlanetary;
    const CompiledBandBMeshletTile crystallineTile =
        buildBandBMeshletTile(leftKey, explorer, crystallineRelief, planetRadiusMeters);
    bool allCrystallineWeightsZero = true;
    for (const auto& vertex : crystallineTile.vertices) {
        if (vertex.positionChartAndSteepShellWeight.w > 0.0f) {
            allCrystallineWeightsZero = false;
        }
    }
    const bool crystallineGateOk = !crystallineTile.hasActiveShellBlock &&
                                   crystallineTile.stratigraphicShellBlock.horizonCount == 0U &&
                                   allCrystallineWeightsZero;

    // Band B perimeter skirt check: bottom vertices duplicate top perimeter (x, z) dropped >= 0.20 m with
    // shellWeight=0.
    std::size_t skirtVertexCount = 0U;
    for (std::size_t candidateIndex = 0U; candidateIndex < leftTile.vertices.size(); ++candidateIndex) {
        const glm::vec4 candidate = leftTile.vertices[candidateIndex].positionChartAndSteepShellWeight;
        if (candidate.w != 0.0f) {
            continue;
        }
        for (std::size_t topIndex = 0U; topIndex < candidateIndex; ++topIndex) {
            const glm::vec4 top = leftTile.vertices[topIndex].positionChartAndSteepShellWeight;
            if (std::abs(top.x - candidate.x) < 1.0e-2f && std::abs(top.z - candidate.z) < 1.0e-2f &&
                top.y - candidate.y >= 0.20f) {
                ++skirtVertexCount;
                break;
            }
        }
    }

    const bool passed = bothStratifiedActive && maximumSeamHorizonMismatchMeters < 1.5 &&
                        bandABParityErrorMeters < 2.0 && usesPhysicsCleavage && crystallineGateOk &&
                        skirtVertexCount >= 16U;
    std::printf("[three-band-pass3] stratigraphy | seamErr=%.3fm bandABErr=%.3fm cleavage=%d crystallineZero=%d "
                "bandBSkirtVerts=%zu pass=%d\n",
                maximumSeamHorizonMismatchMeters, bandABParityErrorMeters, usesPhysicsCleavage ? 1 : 0,
                crystallineGateOk ? 1 : 0, skirtVertexCount, passed ? 1 : 0);
    return passed;
}

} // namespace derivean::application::test
