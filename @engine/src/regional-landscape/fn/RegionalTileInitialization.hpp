#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalStructuralFields.hpp"
#include "regional-landscape/fn/RegionalTileCoarseSampling.hpp"
#include "regional-landscape/fn/RegionalTileStructuralSampling.hpp"
#include "regional-landscape/fn/SolveRegionalLandscapeTile.hpp"
#include "regional-landscape/schema/RegionalSolverWorkspace.hpp"

#include <algorithm>
#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::regionalLandscape {

// Fast neighbor-aligned coarse-to-fine tile initialization from L6 planetary fields, global 3D structural geology,
// Phase 2 active volcanism, perimeter L6 macro river inflow, and world-space 3D symmetry breaker.
[[nodiscard]] inline bool initializeRegionalLandscapeTile(const RegionalLandscapeTileKey& tileKey,
                                                          const RegionalTileSolveInputs& solveInputs,
                                                          double nodeSpacingMeters, RegionalSolverWorkspace& workspace,
                                                          RegionalStructuralSiteCaches& siteCaches) {
    if (detail::isRegionalTileUniformZero(tileKey, solveInputs)) {
        return false;
    }
    const auto& grid = *solveInputs.grid;
    const auto& context = *solveInputs.queryContext;
    const auto& processFields = *context.processFields;
    const std::uint32_t cellCount = grid.totalCellCount;
    const double radiusMeters = std::max(solveInputs.planetRadiusMeters, minimumRegionalPlanetRadiusMeters);
    const double cellAreaSquareMeters = nodeSpacingMeters * nodeSpacingMeters;
    const bool hasHydrosphere = context.hasAuthoritativeSurfaceWater && context.hydrosphere != nullptr &&
                                context.hydrosphere->cellWaterDepthMeters.size() == cellCount &&
                                context.hydrosphere->cellWaterSurfaceElevationMeters.size() == cellCount;
    const bool hasWaterProcess = context.hasAuthoritativeSurfaceWater || processFields.hasSurfaceHydrosphere;

    const detail::RegionalTileTangentTable tangentTable =
        detail::buildRegionalTileTangentTable(tileKey, solveInputs.tilesPerCubeFace);
    detail::buildTileStructuralSiteCaches(tileKey, radiusMeters, solveInputs.planetSeed, solveInputs.tilesPerCubeFace,
                                          siteCaches);

    thread_local std::vector<detail::CoarseMacroNodeSample> coarseMacroSamples{};
    thread_local std::vector<detail::CoarseStructuralSample> coarseStructuralSamples{};
    detail::sampleCoarseMacroGrid(solveInputs, tangentTable, hasHydrosphere, hasWaterProcess, coarseMacroSamples);
    detail::sampleCoarseStructuralGrid(tangentTable, radiusMeters, coarseMacroSamples, siteCaches,
                                       coarseStructuralSamples);
    const SymmetryBreakerWaveBasis symmetryBasis = buildSymmetryBreakerWaveBasis(solveInputs.planetSeed);
    std::uint32_t volcanicHintTriangle = 0U;

    for (std::uint32_t rowIndex = 0U; rowIndex < regionalTileGridSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * regionalTileGridSide;
        const std::uint32_t coarseRow0 = rowIndex / detail::coarseMacroGridStride;
        const std::uint32_t coarseRow1 = coarseRow0 + 1U;
        const float macroFracV = static_cast<float>(rowIndex - coarseRow0 * detail::coarseMacroGridStride) * 0.25f;
        const std::uint32_t structuralRow0 = rowIndex / detail::structuralGridStride;
        const std::uint32_t structuralRow1 = structuralRow0 + 1U;
        const float structFracV = static_cast<float>(rowIndex - structuralRow0 * detail::structuralGridStride) * 0.5f;
        const bool isRowPerimeter = rowIndex == 0U || rowIndex + 1U == regionalTileGridSide;

        for (std::uint32_t columnIndex = 0U; columnIndex < regionalTileGridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            const std::uint32_t coarseColumn0 = columnIndex / detail::coarseMacroGridStride;
            const std::uint32_t coarseColumn1 = coarseColumn0 + 1U;
            const float macroFracU =
                static_cast<float>(columnIndex - coarseColumn0 * detail::coarseMacroGridStride) * 0.25f;
            const std::uint32_t structuralColumn0 = columnIndex / detail::structuralGridStride;
            const std::uint32_t structuralColumn1 = structuralColumn0 + 1U;
            const float structFracU =
                static_cast<float>(columnIndex - structuralColumn0 * detail::structuralGridStride) * 0.5f;

            const auto& c00 = coarseMacroSamples[coarseRow0 * detail::coarseMacroGridSide + coarseColumn0];
            const auto& c10 = coarseMacroSamples[coarseRow0 * detail::coarseMacroGridSide + coarseColumn1];
            const auto& c01 = coarseMacroSamples[coarseRow1 * detail::coarseMacroGridSide + coarseColumn0];
            const auto& c11 = coarseMacroSamples[coarseRow1 * detail::coarseMacroGridSide + coarseColumn1];
            const auto& s00 = coarseStructuralSamples[structuralRow0 * detail::structuralGridSide + structuralColumn0];
            const auto& s10 = coarseStructuralSamples[structuralRow0 * detail::structuralGridSide + structuralColumn1];
            const auto& s01 = coarseStructuralSamples[structuralRow1 * detail::structuralGridSide + structuralColumn0];
            const auto& s11 = coarseStructuralSamples[structuralRow1 * detail::structuralGridSide + structuralColumn1];

            const auto interpMacro = [&](auto member) noexcept -> float {
                return detail::bilinearField(c00.*member, c10.*member, c01.*member, c11.*member, macroFracU,
                                             macroFracV);
            };
            const auto interpStruct = [&](auto member) noexcept -> float {
                return detail::bilinearField(s00.*member, s10.*member, s01.*member, s11.*member, structFracU,
                                             structFracV);
            };

            const float macroElevationMeters = interpMacro(&detail::CoarseMacroNodeSample::macroElevationMeters);
            const float smoothMacroDeltaMeters = interpMacro(&detail::CoarseMacroNodeSample::smoothMacroDeltaMeters);
            const float waterSurfaceMeters = interpMacro(&detail::CoarseMacroNodeSample::waterSurfaceElevationMeters);
            const float wetDomainWeight = interpMacro(&detail::CoarseMacroNodeSample::wetDomainWeight);
            const bool isDeepOceanOutlet =
                hasHydrosphere && wetDomainWeight > 0.5f &&
                macroElevationMeters <= (waterSurfaceMeters - static_cast<float>(coastalShelfEvolutionDepthMeters));
            const float symmetryActivityGate = interpMacro(&detail::CoarseMacroNodeSample::symmetryActivityGate);
            const float initialStructuralReliefMeters =
                interpStruct(&detail::CoarseStructuralSample::initialStructuralReliefMeters);
            const bool anyVolcanism = c00.hasActiveVolcanism != 0U || c10.hasActiveVolcanism != 0U ||
                                      c01.hasActiveVolcanism != 0U || c11.hasActiveVolcanism != 0U;
            const bool isInnerBoundaryRing = !isRowPerimeter && columnIndex > 0U &&
                                             columnIndex + 1U < regionalTileGridSide &&
                                             (rowIndex == 1U || rowIndex + 2U == regionalTileGridSide ||
                                              columnIndex == 1U || columnIndex + 2U == regionalTileGridSide);

            glm::dvec3 unitDirection{};
            if (symmetryActivityGate > 1.0e-5f || anyVolcanism || isInnerBoundaryRing) {
                unitDirection = tangentTable.unitDirectionAt(columnIndex, rowIndex);
            }
            const double symmetryBreakerMeters =
                symmetryActivityGate > 1.0e-5f
                    ? evaluateInitialSymmetryBreakerWithBasis(symmetryBasis, unitDirection * radiusMeters,
                                                              static_cast<double>(symmetryActivityGate))
                    : 0.0;

            double constructiveVolcanicDeltaMeters = 0.0;
            float volcanicConeWeight = 0.0f;
            float volcanicCalderaWeight = 0.0f;
            if (anyVolcanism) {
                constructiveVolcanicDeltaMeters = detail::evaluateFineActiveVolcanicHeight(
                    solveInputs, unitDirection, radiusMeters, static_cast<double>(macroElevationMeters),
                    static_cast<double>(interpMacro(&detail::CoarseMacroNodeSample::surfaceTemperatureKelvin)),
                    static_cast<double>(interpMacro(&detail::CoarseMacroNodeSample::liquidFraction)),
                    static_cast<double>(waterSurfaceMeters),
                    static_cast<double>(interpMacro(&detail::CoarseMacroNodeSample::wetWeightSum)),
                    static_cast<double>(wetDomainWeight), volcanicHintTriangle, volcanicConeWeight,
                    volcanicCalderaWeight);
            }

            const float externalInflowAreaSquareMeters =
                (isInnerBoundaryRing && hasWaterProcess && !isDeepOceanOutlet)
                    ? detail::computePerimeterExternalInflowArea(tangentTable, c00, c10, c01, c11, macroFracU,
                                                                 macroFracV, columnIndex, rowIndex, unitDirection,
                                                                 cellAreaSquareMeters)
                    : 0.0f;
            const float initialSoil = interpMacro(&detail::CoarseMacroNodeSample::initialSoilThicknessMeters);
            const float baseResistance = interpMacro(&detail::CoarseMacroNodeSample::baseBedrockResistance);
            const bool isGridPerimeter =
                isRowPerimeter || columnIndex == 0U || columnIndex + 1U == regionalTileGridSide;

            workspace.physicalInputs[nodeIndex] = RegionalNodePhysicalInputs{
                .macroElevationMeters = macroElevationMeters,
                .effectiveBaseLevelMeters = interpMacro(&detail::CoarseMacroNodeSample::effectiveBaseLevelMeters),
                .solidCrustMask = interpMacro(&detail::CoarseMacroNodeSample::solidCrustMask),
                .localRunoffWeight = interpMacro(&detail::CoarseMacroNodeSample::localRunoffWeight),
                .externalInflowAreaSquareMeters = externalInflowAreaSquareMeters,
                .baseRockErodibilityPerYear = interpMacro(&detail::CoarseMacroNodeSample::baseRockErodibilityPerYear),
                .baseBedrockResistance = baseResistance,
                .sedimentaryStratigraphyWeight =
                    interpMacro(&detail::CoarseMacroNodeSample::sedimentaryStratigraphyWeight),
                .stratigraphyCompositionBias = interpMacro(&detail::CoarseMacroNodeSample::stratigraphyCompositionBias),
                .stratigraphicTiltOffsetMeters =
                    interpStruct(&detail::CoarseStructuralSample::stratigraphicTiltOffsetMeters),
                .faultErodibilityMultiplier = interpStruct(&detail::CoarseStructuralSample::faultErodibilityMultiplier),
                .faultFractureWeight = interpStruct(&detail::CoarseStructuralSample::faultFractureWeight),
                .igneousDikeMultiplier = interpStruct(&detail::CoarseStructuralSample::igneousDikeMultiplier),
                .criticalSlopeGradient = interpMacro(&detail::CoarseMacroNodeSample::criticalSlopeGradient),
                .hillslopeDiffusivitySquareMetersPerYear =
                    interpMacro(&detail::CoarseMacroNodeSample::hillslopeDiffusivitySquareMetersPerYear),
                .dryMassWastingWeight = interpMacro(&detail::CoarseMacroNodeSample::dryMassWastingWeight),
                .glacierWeight = interpMacro(&detail::CoarseMacroNodeSample::glacierWeight),
                .soilMantleWeight = interpMacro(&detail::CoarseMacroNodeSample::soilMantleWeight),
                .initialSoilThicknessMeters = initialSoil,
                .constructiveVolcanicDeltaMeters = static_cast<float>(constructiveVolcanicDeltaMeters),
                .volcanicConeWeight = volcanicConeWeight,
                .volcanicCalderaWeight = volcanicCalderaWeight,
                .isBoundaryOutlet = isGridPerimeter ? std::uint8_t{1U} : std::uint8_t{0U},
                .hasSurfaceHydrosphere = hasWaterProcess ? std::uint8_t{1U} : std::uint8_t{0U},
                .hasSubmergedOceanBaseLevel = isDeepOceanOutlet ? std::uint8_t{1U} : std::uint8_t{0U},
            };
            workspace.elevationMeters[nodeIndex] = static_cast<float>(
                static_cast<double>(macroElevationMeters) + static_cast<double>(smoothMacroDeltaMeters) +
                static_cast<double>(initialStructuralReliefMeters) + constructiveVolcanicDeltaMeters +
                symmetryBreakerMeters);
            workspace.sedimentAlluviumDepthMeters[nodeIndex] = initialSoil;
            workspace.talusDepthMeters[nodeIndex] = 0.0f;
            workspace.fluvialIncisionDeltaMeters[nodeIndex] = 0.0f;
            workspace.glacialReliefDeltaMeters[nodeIndex] = 0.0f;
            workspace.glacialTroughWeight[nodeIndex] = 0.0f;
            workspace.dynamicBedrockResistance[nodeIndex] = baseResistance;
        }
    }
    return true;
}

} // namespace derivean::engine::regionalLandscape
