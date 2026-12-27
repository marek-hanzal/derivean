#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalStructuralFields.hpp"
#include "regional-landscape/fn/RegionalTileCoarseSampling.hpp"
#include "regional-landscape/fn/SolveRegionalLandscapeTile.hpp"
#include "surface-relief/fn/EvaluateGlacialAndVolcanicRelief.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::regionalLandscape::detail {

struct CoarseStructuralSample {
    float stratigraphicTiltOffsetMeters = 0.0f;
    float foldAnticlineCosine = 0.0f;
    float faultErodibilityMultiplier = 1.0f;
    float faultFractureWeight = 0.0f;
    float igneousDikeMultiplier = 1.0f;
};

[[nodiscard]] inline float bilinearField(float northWest, float northEast, float southWest, float southEast,
                                         float fractionU, float fractionV) noexcept {
    const float top = northWest + fractionU * (northEast - northWest);
    const float bottom = southWest + fractionU * (southEast - southWest);
    return top + fractionV * (bottom - top);
}

inline void sampleCoarseStructuralGrid(const RegionalTileTangentTable& tangentTable, double radiusMeters,
                                       const std::vector<CoarseMacroNodeSample>& coarseSamples,
                                       const RegionalStructuralSiteCaches& siteCaches,
                                       std::vector<CoarseStructuralSample>& structuralSamplesOut) {
    structuralSamplesOut.resize(static_cast<std::size_t>(structuralGridSide) * structuralGridSide);
    for (std::uint32_t structuralRow = 0U; structuralRow < structuralGridSide; ++structuralRow) {
        const std::uint32_t gridRow = structuralRow * structuralGridStride;
        const std::uint32_t coarseRow0 = std::min(gridRow / coarseMacroGridStride, coarseMacroGridSide - 2U);
        const std::uint32_t coarseRow1 = coarseRow0 + 1U;
        const float fractionV =
            static_cast<float>(gridRow - coarseRow0 * coarseMacroGridStride) * (1.0f / coarseMacroGridStride);
        for (std::uint32_t structuralColumn = 0U; structuralColumn < structuralGridSide; ++structuralColumn) {
            const std::uint32_t gridColumn = structuralColumn * structuralGridStride;
            const std::uint32_t coarseColumn0 = std::min(gridColumn / coarseMacroGridStride, coarseMacroGridSide - 2U);
            const std::uint32_t coarseColumn1 = coarseColumn0 + 1U;
            const float fractionU =
                static_cast<float>(gridColumn - coarseColumn0 * coarseMacroGridStride) * (1.0f / coarseMacroGridStride);

            const CoarseMacroNodeSample& macroCorner00 =
                coarseSamples[coarseRow0 * coarseMacroGridSide + coarseColumn0];
            const CoarseMacroNodeSample& macroCorner10 =
                coarseSamples[coarseRow0 * coarseMacroGridSide + coarseColumn1];
            const CoarseMacroNodeSample& macroCorner01 =
                coarseSamples[coarseRow1 * coarseMacroGridSide + coarseColumn0];
            const CoarseMacroNodeSample& macroCorner11 =
                coarseSamples[coarseRow1 * coarseMacroGridSide + coarseColumn1];

            const double damageLevel =
                bilinearField(macroCorner00.damageLevel, macroCorner10.damageLevel, macroCorner01.damageLevel,
                              macroCorner11.damageLevel, fractionU, fractionV);
            const double strikeCoherence =
                bilinearField(macroCorner00.strikeCoherence, macroCorner10.strikeCoherence,
                              macroCorner01.strikeCoherence, macroCorner11.strikeCoherence, fractionU, fractionV);
            const double foldDipRadians =
                bilinearField(macroCorner00.foldDipRadians, macroCorner10.foldDipRadians, macroCorner01.foldDipRadians,
                              macroCorner11.foldDipRadians, fractionU, fractionV);
            const double volcanicRiftGate =
                bilinearField(macroCorner00.volcanicRiftGate, macroCorner10.volcanicRiftGate,
                              macroCorner01.volcanicRiftGate, macroCorner11.volcanicRiftGate, fractionU, fractionV);
            if (!(damageLevel > 0.12 && strikeCoherence > 0.15) &&
                !(foldDipRadians > 1.0e-3 && strikeCoherence > 0.15) && !(volcanicRiftGate > 0.05)) {
                structuralSamplesOut[structuralRow * structuralGridSide + structuralColumn] = CoarseStructuralSample{};
                continue;
            }
            const glm::dvec3 unitDirection = tangentTable.unitDirectionAt(gridColumn, gridRow);
            const auto alignedSign = [&](const CoarseMacroNodeSample& corner) noexcept -> float {
                const float alignment = macroCorner00.strikeWorldX * corner.strikeWorldX +
                                        macroCorner00.strikeWorldY * corner.strikeWorldY +
                                        macroCorner00.strikeWorldZ * corner.strikeWorldZ;
                return alignment < 0.0f ? -1.0f : 1.0f;
            };
            const float sign10 = alignedSign(macroCorner10);
            const float sign01 = alignedSign(macroCorner01);
            const float sign11 = alignedSign(macroCorner11);
            const glm::dvec3 rawStrike{
                bilinearField(macroCorner00.strikeWorldX, sign10 * macroCorner10.strikeWorldX,
                              sign01 * macroCorner01.strikeWorldX, sign11 * macroCorner11.strikeWorldX, fractionU,
                              fractionV),
                bilinearField(macroCorner00.strikeWorldY, sign10 * macroCorner10.strikeWorldY,
                              sign01 * macroCorner01.strikeWorldY, sign11 * macroCorner11.strikeWorldY, fractionU,
                              fractionV),
                bilinearField(macroCorner00.strikeWorldZ, sign10 * macroCorner10.strikeWorldZ,
                              sign01 * macroCorner01.strikeWorldZ, sign11 * macroCorner11.strikeWorldZ, fractionU,
                              fractionV),
            };
            const glm::dvec3 tangentStrike = rawStrike - glm::dot(rawStrike, unitDirection) * unitDirection;
            const double strikeLength = glm::length(tangentStrike);
            glm::dvec3 strikeUnit{};
            if (strikeLength > 1.0e-6) {
                strikeUnit = tangentStrike / strikeLength;
            } else {
                // Spherical tangent fallback guarantees face-invariant strike orientation across cube-face seams.
                glm::dvec3 eastUnit{1.0, 0.0, 0.0};
                glm::dvec3 northUnit{0.0, 1.0, 0.0};
                surfaceExplorer::detail::computeSphericalEastNorthAxes(unitDirection, eastUnit, northUnit);
                strikeUnit = eastUnit;
            }
            const glm::dvec3 crossStrikeUnit = glm::normalize(glm::cross(strikeUnit, unitDirection));
            const RegionalStructuralEvaluation structural = evaluateRegionalStructuralFields(
                unitDirection * radiusMeters, strikeUnit, crossStrikeUnit, siteCaches.faultCache, siteCaches.foldCache,
                siteCaches.dikeCache, damageLevel, strikeCoherence, foldDipRadians, volcanicRiftGate);
            structuralSamplesOut[structuralRow * structuralGridSide + structuralColumn] = CoarseStructuralSample{
                .stratigraphicTiltOffsetMeters = static_cast<float>(structural.stratigraphicTiltOffsetMeters),
                .foldAnticlineCosine = static_cast<float>(structural.foldAnticlineCosine),
                .faultErodibilityMultiplier = static_cast<float>(structural.faultErodibilityMultiplier),
                .faultFractureWeight = static_cast<float>(structural.faultFractureWeight),
                .igneousDikeMultiplier = static_cast<float>(structural.igneousDikeMultiplier),
            };
        }
    }
}

[[nodiscard]] inline double evaluateFineActiveVolcanicHeight(
    const RegionalTileSolveInputs& solveInputs, const glm::dvec3& unitDirection, double radiusMeters,
    double macroElevationMeters, double surfaceTemperatureKelvin, double liquidFraction,
    double waterSurfaceElevationMeters, double wetWeightSum, double wetDomainWeight, std::uint32_t& hintTriangleIndex,
    float& volcanicConeWeightOut, float& volcanicCalderaWeightOut) noexcept {
    const auto& grid = *solveInputs.grid;
    const auto& context = *solveInputs.queryContext;
    const auto& processFields = *context.processFields;
    const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
        grid, core::Vector3Double{unitDirection.x, unitDirection.y, unitDirection.z}, hintTriangleIndex, false);
    std::array<surfaceExplorer::SurfaceProcessPointSample, 3U> corners{};
    std::array<glm::dvec3, 3U> cornerDirections{};
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = location.vertexCellIndices[corner];
        corners[corner] =
            surfaceExplorer::gatherSurfaceProcessCornerSample(processFields, context.cellPlasticDamages, cellIndex);
        const auto& cellDirection = grid.cellDirections[cellIndex];
        cornerDirections[corner] = {cellDirection.coordinateX, cellDirection.coordinateY, cellDirection.coordinateZ};
    }
    const auto processSample = surfaceExplorer::interpolateSurfaceProcessCornerSamples(
        corners, location.barycentricWeights, true, &cornerDirections, &unitDirection);
    if (!surfaceExplorer::isConstructiveVolcanicReliefPotentiallyActive(processSample)) {
        return 0.0;
    }
    surfaceExplorer::GlacialAndVolcanicReliefQuery volcanicQuery{};
    volcanicQuery.unitDirection = unitDirection;
    volcanicQuery.planetRadiusMeters = radiusMeters;
    volcanicQuery.planetSeed = solveInputs.planetSeed;
    volcanicQuery.preElevationMeters = macroElevationMeters;
    volcanicQuery.macroBaseElevationMeters = macroElevationMeters;
    volcanicQuery.waterSurfaceElevationMeters = waterSurfaceElevationMeters;
    volcanicQuery.wetWeightSum = wetWeightSum;
    volcanicQuery.wetDomainWeight = wetDomainWeight;
    volcanicQuery.environmentalLapseRateKelvinPerMeter = processFields.environmentalLapseRateKelvinPerMeter;
    volcanicQuery.surfaceTemperatureKelvin = surfaceTemperatureKelvin;
    volcanicQuery.liquidMassFraction = liquidFraction;
    volcanicQuery.preGradientEastNorth = {static_cast<double>(processSample.topographicGradientEast),
                                          static_cast<double>(processSample.topographicGradientNorth)};
    volcanicQuery.processSample = processSample;
    const auto sample = surfaceExplorer::evaluateConstructiveVolcanicRelief(volcanicQuery);
    if (!sample.applied) {
        return 0.0;
    }
    volcanicConeWeightOut = sample.volcanicConeWeight;
    volcanicCalderaWeightOut = sample.volcanicCalderaWeight;
    return sample.elevationDeltaMeters;
}

// Grid-discretization perimeter inflow boundary condition: maps authoritative L6 macro river discharge entering the
// tile inner boundary ring into equivalent upstream cell-area scale (capped at 400 grid cells per boundary node).
[[nodiscard]] inline float computePerimeterExternalInflowArea(
    const RegionalTileTangentTable& tangentTable, const CoarseMacroNodeSample& macroCorner00,
    const CoarseMacroNodeSample& macroCorner10, const CoarseMacroNodeSample& macroCorner01,
    const CoarseMacroNodeSample& macroCorner11, float macroFractionU, float macroFractionV, std::uint32_t columnIndex,
    std::uint32_t rowIndex, const glm::dvec3& unitDirection, double cellAreaSquareMeters) noexcept {
    const float discharge = bilinearField(
        macroCorner00.runoffDischargeCubicMetersPerSecond, macroCorner10.runoffDischargeCubicMetersPerSecond,
        macroCorner01.runoffDischargeCubicMetersPerSecond, macroCorner11.runoffDischargeCubicMetersPerSecond,
        macroFractionU, macroFractionV);
    if (!(discharge > 1.0f)) {
        return 0.0f;
    }
    const glm::dvec3 flowWorld{
        bilinearField(macroCorner00.downhillFlowWorldX, macroCorner10.downhillFlowWorldX,
                      macroCorner01.downhillFlowWorldX, macroCorner11.downhillFlowWorldX, macroFractionU,
                      macroFractionV),
        bilinearField(macroCorner00.downhillFlowWorldY, macroCorner10.downhillFlowWorldY,
                      macroCorner01.downhillFlowWorldY, macroCorner11.downhillFlowWorldY, macroFractionU,
                      macroFractionV),
        bilinearField(macroCorner00.downhillFlowWorldZ, macroCorner10.downhillFlowWorldZ,
                      macroCorner01.downhillFlowWorldZ, macroCorner11.downhillFlowWorldZ, macroFractionU,
                      macroFractionV),
    };
    const double flowLength = glm::length(flowWorld);
    if (!(flowLength > 1.0e-6)) {
        return 0.0f;
    }
    const std::uint32_t targetColumn =
        columnIndex == 1U ? 2U : (columnIndex + 2U == regionalTileGridSide ? (columnIndex - 1U) : columnIndex);
    const std::uint32_t targetRow =
        rowIndex == 1U ? 2U : (rowIndex + 2U == regionalTileGridSide ? (rowIndex - 1U) : rowIndex);
    const glm::dvec3 inwardDirection =
        glm::normalize(tangentTable.unitDirectionAt(targetColumn, targetRow) - unitDirection);
    const double inwardAlignment = glm::dot(flowWorld / flowLength, inwardDirection);
    if (!(inwardAlignment > 0.15)) {
        return 0.0f;
    }
    const double equivalentArea = static_cast<double>(discharge) / referencePrecipitationMetersPerSecond;
    return static_cast<float>(0.15 * inwardAlignment * std::min(equivalentArea, 400.0 * cellAreaSquareMeters));
}

} // namespace derivean::engine::regionalLandscape::detail
