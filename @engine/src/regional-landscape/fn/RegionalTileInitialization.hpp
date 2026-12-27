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

// Fast neighbor-aligned coarse-to-fine tile initialization from L6 planetary fields, 3D differential lithology and
// bedding tilt, Phase 2 active volcanism, perimeter L6 macro river inflow, and world-space 3D symmetry breaker.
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
        const float macroFractionV = static_cast<float>(rowIndex - coarseRow0 * detail::coarseMacroGridStride) * 0.25f;
        const std::uint32_t structuralRow0 = rowIndex / detail::structuralGridStride;
        const std::uint32_t structuralRow1 = structuralRow0 + 1U;
        const float structuralFractionV =
            static_cast<float>(rowIndex - structuralRow0 * detail::structuralGridStride) * 0.5f;
        const bool isRowPerimeter = rowIndex == 0U || rowIndex + 1U == regionalTileGridSide;

        for (std::uint32_t columnIndex = 0U; columnIndex < regionalTileGridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            const std::uint32_t coarseColumn0 = columnIndex / detail::coarseMacroGridStride;
            const std::uint32_t coarseColumn1 = coarseColumn0 + 1U;
            const float macroFractionU =
                static_cast<float>(columnIndex - coarseColumn0 * detail::coarseMacroGridStride) * 0.25f;
            const std::uint32_t structuralColumn0 = columnIndex / detail::structuralGridStride;
            const std::uint32_t structuralColumn1 = structuralColumn0 + 1U;
            const float structuralFractionU =
                static_cast<float>(columnIndex - structuralColumn0 * detail::structuralGridStride) * 0.5f;

            const auto& macroCorner00 = coarseMacroSamples[coarseRow0 * detail::coarseMacroGridSide + coarseColumn0];
            const auto& macroCorner10 = coarseMacroSamples[coarseRow0 * detail::coarseMacroGridSide + coarseColumn1];
            const auto& macroCorner01 = coarseMacroSamples[coarseRow1 * detail::coarseMacroGridSide + coarseColumn0];
            const auto& macroCorner11 = coarseMacroSamples[coarseRow1 * detail::coarseMacroGridSide + coarseColumn1];
            const auto& structuralCorner00 =
                coarseStructuralSamples[structuralRow0 * detail::structuralGridSide + structuralColumn0];
            const auto& structuralCorner10 =
                coarseStructuralSamples[structuralRow0 * detail::structuralGridSide + structuralColumn1];
            const auto& structuralCorner01 =
                coarseStructuralSamples[structuralRow1 * detail::structuralGridSide + structuralColumn0];
            const auto& structuralCorner11 =
                coarseStructuralSamples[structuralRow1 * detail::structuralGridSide + structuralColumn1];

            const auto interpolateMacroField = [&](auto member) noexcept -> float {
                return detail::bilinearField(macroCorner00.*member, macroCorner10.*member, macroCorner01.*member,
                                             macroCorner11.*member, macroFractionU, macroFractionV);
            };
            const auto interpolateStructuralField = [&](auto member) noexcept -> float {
                return detail::bilinearField(structuralCorner00.*member, structuralCorner10.*member,
                                             structuralCorner01.*member, structuralCorner11.*member,
                                             structuralFractionU, structuralFractionV);
            };

            const float macroElevationMeters =
                interpolateMacroField(&detail::CoarseMacroNodeSample::macroElevationMeters);
            const float smoothMacroDeltaMeters =
                interpolateMacroField(&detail::CoarseMacroNodeSample::smoothMacroDeltaMeters);
            const float waterSurfaceMeters =
                interpolateMacroField(&detail::CoarseMacroNodeSample::waterSurfaceElevationMeters);
            const float wetDomainWeight = interpolateMacroField(&detail::CoarseMacroNodeSample::wetDomainWeight);
            const bool isDeepOceanOutlet =
                hasHydrosphere && wetDomainWeight > 0.5f &&
                macroElevationMeters <= (waterSurfaceMeters - static_cast<float>(coastalShelfEvolutionDepthMeters));
            const float symmetryActivityGate =
                interpolateMacroField(&detail::CoarseMacroNodeSample::symmetryActivityGate);
            const float dryLandRedistributionMask =
                interpolateMacroField(&detail::CoarseMacroNodeSample::dryLandRedistributionMask);
            const float rawTectonicUpliftRateMetersPerYear =
                interpolateMacroField(&detail::CoarseMacroNodeSample::tectonicUpliftRateMetersPerYear);
            const bool anyVolcanism = macroCorner00.hasActiveVolcanism != 0U ||
                                      macroCorner10.hasActiveVolcanism != 0U ||
                                      macroCorner01.hasActiveVolcanism != 0U || macroCorner11.hasActiveVolcanism != 0U;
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
                    static_cast<double>(
                        interpolateMacroField(&detail::CoarseMacroNodeSample::surfaceTemperatureKelvin)),
                    static_cast<double>(interpolateMacroField(&detail::CoarseMacroNodeSample::liquidFraction)),
                    static_cast<double>(waterSurfaceMeters),
                    static_cast<double>(interpolateMacroField(&detail::CoarseMacroNodeSample::wetWeightSum)),
                    static_cast<double>(wetDomainWeight), volcanicHintTriangle, volcanicConeWeight,
                    volcanicCalderaWeight);
            }

            const float externalInflowAreaSquareMeters =
                (isInnerBoundaryRing && hasWaterProcess && !isDeepOceanOutlet)
                    ? detail::computePerimeterExternalInflowArea(
                          tangentTable, macroCorner00, macroCorner10, macroCorner01, macroCorner11, macroFractionU,
                          macroFractionV, columnIndex, rowIndex, unitDirection, cellAreaSquareMeters)
                    : 0.0f;
            const float initialSoil = interpolateMacroField(&detail::CoarseMacroNodeSample::initialSoilThicknessMeters);
            const float baseResistance = interpolateMacroField(&detail::CoarseMacroNodeSample::baseBedrockResistance);
            const bool isGridPerimeter =
                isRowPerimeter || columnIndex == 0U || columnIndex + 1U == regionalTileGridSide;
            const float foldAnticlineCosine =
                interpolateStructuralField(&detail::CoarseStructuralSample::foldAnticlineCosine);
            const float faultFractureWeight =
                interpolateStructuralField(&detail::CoarseStructuralSample::faultFractureWeight);
            // Partition Airy-compensated convergence uplift across world-space fold-and-thrust ridges vs synclinal /
            // faulted valleys when brittle deformation is active (exact 1.0 uniform uplift on undeformed plateaus;
            // exact linear scaling with convergence rate).
            const float foldUpliftPartitionFactor =
                std::clamp(1.0f + 0.92f * foldAnticlineCosine, 0.10f, 1.92f) * (1.0f - 0.58f * faultFractureWeight);
            const float tectonicUpliftRateMetersPerYear =
                rawTectonicUpliftRateMetersPerYear * dryLandRedistributionMask * foldUpliftPartitionFactor;

            workspace.physicalInputs[nodeIndex] = RegionalNodePhysicalInputs{
                .macroElevationMeters = macroElevationMeters,
                .smoothMacroDeltaMeters = smoothMacroDeltaMeters,
                .effectiveBaseLevelMeters =
                    interpolateMacroField(&detail::CoarseMacroNodeSample::effectiveBaseLevelMeters),
                .solidCrustMask = interpolateMacroField(&detail::CoarseMacroNodeSample::solidCrustMask),
                .localRunoffWeight = interpolateMacroField(&detail::CoarseMacroNodeSample::localRunoffWeight),
                .externalInflowAreaSquareMeters = externalInflowAreaSquareMeters,
                .baseRockErodibilityPerYear =
                    interpolateMacroField(&detail::CoarseMacroNodeSample::baseRockErodibilityPerYear),
                .baseBedrockResistance = baseResistance,
                .sedimentaryStratigraphyWeight =
                    interpolateMacroField(&detail::CoarseMacroNodeSample::sedimentaryStratigraphyWeight),
                .stratigraphyCompositionBias =
                    interpolateMacroField(&detail::CoarseMacroNodeSample::stratigraphyCompositionBias),
                .stratigraphicTiltOffsetMeters =
                    interpolateStructuralField(&detail::CoarseStructuralSample::stratigraphicTiltOffsetMeters),
                .faultErodibilityMultiplier =
                    interpolateStructuralField(&detail::CoarseStructuralSample::faultErodibilityMultiplier),
                .faultFractureWeight = interpolateStructuralField(&detail::CoarseStructuralSample::faultFractureWeight),
                .igneousDikeMultiplier =
                    interpolateStructuralField(&detail::CoarseStructuralSample::igneousDikeMultiplier),
                .criticalSlopeGradient = interpolateMacroField(&detail::CoarseMacroNodeSample::criticalSlopeGradient),
                .hillslopeDiffusivitySquareMetersPerYear =
                    interpolateMacroField(&detail::CoarseMacroNodeSample::hillslopeDiffusivitySquareMetersPerYear),
                .dryMassWastingWeight = interpolateMacroField(&detail::CoarseMacroNodeSample::dryMassWastingWeight),
                .glacierWeight = interpolateMacroField(&detail::CoarseMacroNodeSample::glacierWeight),
                .soilMantleWeight = interpolateMacroField(&detail::CoarseMacroNodeSample::soilMantleWeight),
                .initialSoilThicknessMeters = initialSoil,
                .constructiveVolcanicDeltaMeters = static_cast<float>(constructiveVolcanicDeltaMeters),
                .volcanicConeWeight = volcanicConeWeight,
                .volcanicCalderaWeight = volcanicCalderaWeight,
                .tectonicUpliftRateMetersPerYear = tectonicUpliftRateMetersPerYear,
                .dryLandRedistributionMask = dryLandRedistributionMask,
                .isBoundaryOutlet = isGridPerimeter ? std::uint8_t{1U} : std::uint8_t{0U},
                .hasSurfaceHydrosphere = hasWaterProcess ? std::uint8_t{1U} : std::uint8_t{0U},
                .hasSubmergedOceanBaseLevel = isDeepOceanOutlet ? std::uint8_t{1U} : std::uint8_t{0U},
            };
            workspace.elevationMeters[nodeIndex] = static_cast<float>(
                static_cast<double>(macroElevationMeters) + static_cast<double>(smoothMacroDeltaMeters) +
                constructiveVolcanicDeltaMeters + symmetryBreakerMeters);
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
