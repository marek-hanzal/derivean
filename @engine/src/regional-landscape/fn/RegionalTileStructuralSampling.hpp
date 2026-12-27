#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalStructuralFields.hpp"
#include "regional-landscape/fn/RegionalTileCoarseSampling.hpp"
#include "regional-landscape/fn/SolveRegionalLandscapeTile.hpp"
#include "surface-relief/fn/EvaluateGlacialAndVolcanicRelief.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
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
    float initialStructuralReliefMeters = 0.0f;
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

            const CoarseMacroNodeSample& c00 = coarseSamples[coarseRow0 * coarseMacroGridSide + coarseColumn0];
            const CoarseMacroNodeSample& c10 = coarseSamples[coarseRow0 * coarseMacroGridSide + coarseColumn1];
            const CoarseMacroNodeSample& c01 = coarseSamples[coarseRow1 * coarseMacroGridSide + coarseColumn0];
            const CoarseMacroNodeSample& c11 = coarseSamples[coarseRow1 * coarseMacroGridSide + coarseColumn1];

            const double damageLevel =
                bilinearField(c00.damageLevel, c10.damageLevel, c01.damageLevel, c11.damageLevel, fractionU, fractionV);
            const double strikeCoherence = bilinearField(c00.strikeCoherence, c10.strikeCoherence, c01.strikeCoherence,
                                                         c11.strikeCoherence, fractionU, fractionV);
            const double foldDipRadians = bilinearField(c00.foldDipRadians, c10.foldDipRadians, c01.foldDipRadians,
                                                        c11.foldDipRadians, fractionU, fractionV);
            const double orogenicStructuralGate =
                bilinearField(c00.orogenicStructuralGate, c10.orogenicStructuralGate, c01.orogenicStructuralGate,
                              c11.orogenicStructuralGate, fractionU, fractionV);
            const double volcanicRiftGate =
                bilinearField(c00.volcanicRiftGate, c10.volcanicRiftGate, c01.volcanicRiftGate, c11.volcanicRiftGate,
                              fractionU, fractionV);
            if (!(damageLevel > 0.15 && strikeCoherence > 0.20) &&
                !(foldDipRadians > 1.0e-3 && strikeCoherence > 0.15) && !(orogenicStructuralGate > 1.0e-4) &&
                !(volcanicRiftGate > 0.05)) {
                structuralSamplesOut[structuralRow * structuralGridSide + structuralColumn] = CoarseStructuralSample{};
                continue;
            }
            const glm::dvec3 unitDirection = tangentTable.unitDirectionAt(gridColumn, gridRow);
            const auto alignedSign = [&](const CoarseMacroNodeSample& corner) noexcept -> float {
                const float alignment = c00.strikeWorldX * corner.strikeWorldX +
                                        c00.strikeWorldY * corner.strikeWorldY + c00.strikeWorldZ * corner.strikeWorldZ;
                return alignment < 0.0f ? -1.0f : 1.0f;
            };
            const float sign10 = alignedSign(c10);
            const float sign01 = alignedSign(c01);
            const float sign11 = alignedSign(c11);
            const glm::dvec3 rawStrike{
                bilinearField(c00.strikeWorldX, sign10 * c10.strikeWorldX, sign01 * c01.strikeWorldX,
                              sign11 * c11.strikeWorldX, fractionU, fractionV),
                bilinearField(c00.strikeWorldY, sign10 * c10.strikeWorldY, sign01 * c01.strikeWorldY,
                              sign11 * c11.strikeWorldY, fractionU, fractionV),
                bilinearField(c00.strikeWorldZ, sign10 * c10.strikeWorldZ, sign01 * c01.strikeWorldZ,
                              sign11 * c11.strikeWorldZ, fractionU, fractionV),
            };
            const double scarpPolarityCrossStrike = bilinearField(
                c00.scarpPolarityCrossStrike, sign10 * c10.scarpPolarityCrossStrike,
                sign01 * c01.scarpPolarityCrossStrike, sign11 * c11.scarpPolarityCrossStrike, fractionU, fractionV);
            const glm::dvec3 tangentStrike = rawStrike - glm::dot(rawStrike, unitDirection) * unitDirection;
            const double strikeLength = glm::length(tangentStrike);
            const glm::dvec3 strikeUnit =
                strikeLength > 1.0e-6 ? (tangentStrike / strikeLength) : tangentTable.faceBasis.axisU;
            const glm::dvec3 crossStrikeUnit = glm::normalize(glm::cross(strikeUnit, unitDirection));
            const RegionalStructuralEvaluation structural = evaluateRegionalStructuralFields(
                unitDirection * radiusMeters, strikeUnit, crossStrikeUnit, siteCaches.faultCache, siteCaches.foldCache,
                siteCaches.dikeCache, damageLevel, strikeCoherence, foldDipRadians, scarpPolarityCrossStrike,
                orogenicStructuralGate, volcanicRiftGate);
            structuralSamplesOut[structuralRow * structuralGridSide + structuralColumn] = CoarseStructuralSample{
                .stratigraphicTiltOffsetMeters = static_cast<float>(structural.stratigraphicTiltOffsetMeters),
                .initialStructuralReliefMeters = static_cast<float>(structural.initialStructuralReliefMeters),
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

[[nodiscard]] inline float computePerimeterExternalInflowArea(
    const RegionalTileTangentTable& tangentTable, const CoarseMacroNodeSample& c00, const CoarseMacroNodeSample& c10,
    const CoarseMacroNodeSample& c01, const CoarseMacroNodeSample& c11, float macroFracU, float macroFracV,
    std::uint32_t columnIndex, std::uint32_t rowIndex, const glm::dvec3& unitDirection,
    double cellAreaSquareMeters) noexcept {
    const float discharge = bilinearField(
        c00.runoffDischargeCubicMetersPerSecond, c10.runoffDischargeCubicMetersPerSecond,
        c01.runoffDischargeCubicMetersPerSecond, c11.runoffDischargeCubicMetersPerSecond, macroFracU, macroFracV);
    if (!(discharge > 1.0f)) {
        return 0.0f;
    }
    const glm::dvec3 flowWorld{
        bilinearField(c00.downhillFlowWorldX, c10.downhillFlowWorldX, c01.downhillFlowWorldX, c11.downhillFlowWorldX,
                      macroFracU, macroFracV),
        bilinearField(c00.downhillFlowWorldY, c10.downhillFlowWorldY, c01.downhillFlowWorldY, c11.downhillFlowWorldY,
                      macroFracU, macroFracV),
        bilinearField(c00.downhillFlowWorldZ, c10.downhillFlowWorldZ, c01.downhillFlowWorldZ, c11.downhillFlowWorldZ,
                      macroFracU, macroFracV),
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
