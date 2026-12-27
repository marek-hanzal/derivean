// Cohesive regional-tile coarse macro sampling pass evaluating Airy uplift, runoff, intrusion/symmetry gates, and
// cubic Hermite macro elevation on the 4x coarse grid (274 lines).
#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalCubeProjection.hpp"
#include "regional-landscape/fn/RegionalLithologyAndErodibility.hpp"
#include "regional-landscape/fn/RegionalMacroInterpolation.hpp"
#include "regional-landscape/fn/RegionalStructuralFields.hpp"
#include "regional-landscape/fn/RegionalTileForcingHelpers.hpp"
#include "regional-landscape/fn/RegionalTileTangentTable.hpp"
#include "surface-relief/fn/EvaluateGlacialAndVolcanicRelief.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::engine::regionalLandscape::detail {

inline constexpr std::uint32_t coarseMacroGridStride = 4U;
inline constexpr std::uint32_t coarseMacroGridSide = (regionalTileGridSide / coarseMacroGridStride) + 1U;
inline constexpr std::uint32_t structuralGridStride = 2U;
inline constexpr std::uint32_t structuralGridSide = (regionalTileGridSide / structuralGridStride) + 1U;

struct CoarseMacroNodeSample {
    float macroElevationMeters = 0.0f;
    float smoothMacroDeltaMeters = 0.0f;
    float effectiveBaseLevelMeters = 0.0f;
    float waterSurfaceElevationMeters = 0.0f;
    float wetDomainWeight = 0.0f;
    float wetWeightSum = 0.0f;
    float surfaceTemperatureKelvin = 288.0f;
    float liquidFraction = 0.0f;
    float solidCrustMask = 1.0f;
    float dryLandRedistributionMask = 0.0f;
    float tectonicUpliftRateMetersPerYear = 0.0f;
    float localRunoffWeight = 0.0f;
    float dryMassWastingWeight = 1.0f;
    float glacierWeight = 0.0f;
    float baseRockErodibilityPerYear = 0.0f;
    float baseBedrockResistance = 0.5f;
    float sedimentaryStratigraphyWeight = 0.0f;
    float stratigraphyCompositionBias = 0.0f;
    float criticalSlopeGradient = 1.0f;
    float hillslopeDiffusivitySquareMetersPerYear = 0.005f;
    float soilMantleWeight = 0.0f;
    float initialSoilThicknessMeters = 0.0f;
    float symmetryActivityGate = 0.0f;
    float damageLevel = 0.0f;
    float strikeCoherence = 0.0f;
    float foldDipRadians = 0.0f;
    float volcanicRiftGate = 0.0f;
    float runoffDischargeCubicMetersPerSecond = 0.0f;
    float downhillFlowWorldX = 0.0f;
    float downhillFlowWorldY = 0.0f;
    float downhillFlowWorldZ = 0.0f;
    float strikeWorldX = 1.0f;
    float strikeWorldY = 0.0f;
    float strikeWorldZ = 0.0f;
    std::uint8_t hasActiveVolcanism = 0U;
};

[[nodiscard]] inline double evaluateExtensionalIntrusionGate(double magmaticEdificeThicknessMeters,
                                                             double signedConvergencePerSecond) noexcept {
    const double divergenceRatePerSecond = std::max(0.0, -signedConvergencePerSecond);
    return std::max(regionalSmoothStep(40.0, 350.0, std::max(0.0, magmaticEdificeThicknessMeters)),
                    regionalSmoothStep(1.5e-16, 8.0e-16, divergenceRatePerSecond));
}

[[nodiscard]] inline double evaluateRegionalSymmetryActivityGate(double solidCrustMask, bool isDeepOceanOutlet,
                                                                 double closedBasinEvaporiteIndex, double slopeLevel,
                                                                 double tectonicUpliftRateMetersPerYear,
                                                                 double localRunoffWeight) noexcept {
    if (!(solidCrustMask > 0.0) || isDeepOceanOutlet) {
        return 0.0;
    }
    const double evaporiteSuppression = 1.0 - regionalSmoothStep(0.35, 0.75, closedBasinEvaporiteIndex);
    const double subaerialPlainDrainageDriver =
        0.60 * regionalSmoothStep(0.02, 0.25, localRunoffWeight) * regionalSmoothStep(0.0003, 0.003, slopeLevel);
    const double reliefActivityDriver = std::max({
        regionalSmoothStep(0.006, 0.022, slopeLevel),
        regionalSmoothStep(5.0e-5, 4.0e-4, tectonicUpliftRateMetersPerYear),
        subaerialPlainDrainageDriver,
    });
    return solidCrustMask * evaporiteSuppression * reliefActivityDriver;
}

inline void sampleCoarseMacroGrid(const RegionalTileSolveInputs& solveInputs,
                                  const RegionalTileTangentTable& tangentTable, bool hasHydrosphere,
                                  bool hasWaterProcess, std::vector<CoarseMacroNodeSample>& coarseSamplesOut) {
    coarseSamplesOut.resize(static_cast<std::size_t>(coarseMacroGridSide) * coarseMacroGridSide);
    const auto& grid = *solveInputs.grid;
    const auto& columns = *solveInputs.sourceColumns;
    const auto& context = *solveInputs.queryContext;
    const auto& processFields = *context.processFields;
    const double radiusMeters = std::max(solveInputs.planetRadiusMeters, minimumRegionalPlanetRadiusMeters);

    std::uint32_t hintTriangleIndex = 0U;
    std::uint32_t cachedTriangleIndex = std::numeric_limits<std::uint32_t>::max();
    std::array<surfaceExplorer::SurfaceProcessPointSample, 3U> cachedCorners{};
    std::array<glm::dvec3, 3U> cachedCornerDirections{};
    std::array<double, 3U> cachedCornerElevations{};
    thread_local std::vector<float> smoothElevations{};
    thread_local std::vector<float> smoothGates{};
    smoothElevations.resize(coarseSamplesOut.size());
    smoothGates.resize(coarseSamplesOut.size());

    for (std::uint32_t coarseRow = 0U; coarseRow < coarseMacroGridSide; ++coarseRow) {
        const bool reverseRow = (coarseRow & 1U) != 0U;
        const std::uint32_t gridRow = coarseRow * coarseMacroGridStride;
        for (std::uint32_t stepColumn = 0U; stepColumn < coarseMacroGridSide; ++stepColumn) {
            const std::uint32_t coarseColumn = reverseRow ? (coarseMacroGridSide - 1U - stepColumn) : stepColumn;
            const std::uint32_t gridColumn = coarseColumn * coarseMacroGridStride;
            const glm::dvec3 unitDirection = tangentTable.unitDirectionAt(gridColumn, gridRow);
            const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                grid, core::Vector3Double{unitDirection.x, unitDirection.y, unitDirection.z}, hintTriangleIndex, false);
            if (location.triangleIndex != cachedTriangleIndex) {
                cachedTriangleIndex = location.triangleIndex;
                for (std::size_t corner = 0U; corner < 3U; ++corner) {
                    const std::uint32_t cellIndex = location.vertexCellIndices[corner];
                    cachedCorners[corner] = surfaceExplorer::gatherSurfaceProcessCornerSample(
                        processFields, context.cellPlasticDamages, cellIndex);
                    const auto& cellDirection = grid.cellDirections[cellIndex];
                    cachedCornerDirections[corner] = {cellDirection.coordinateX, cellDirection.coordinateY,
                                                      cellDirection.coordinateZ};
                    cachedCornerElevations[corner] =
                        cellIndex < columns.elevationMeters.size() ? columns.elevationMeters[cellIndex] : 0.0;
                }
            }
            const auto processSample = surfaceExplorer::interpolateSurfaceProcessCornerSamples(
                cachedCorners, location.barycentricWeights, true, &cachedCornerDirections, &unitDirection);
            const double macroElevationMeters = interpolateColumnDouble(
                columns.elevationMeters, location.vertexCellIndices, location.barycentricWeights, 0.0);
            const double smoothMacroElevationMeters =
                evaluateCubicHermiteMacroElevation(cachedCornerElevations, cachedCornerDirections, cachedCorners,
                                                   location.barycentricWeights, radiusMeters);
            const double surfaceTemperatureKelvin = interpolateColumnDouble(
                columns.surfaceTemperatureKelvin, location.vertexCellIndices, location.barycentricWeights, 288.0);
            const double liquidFraction =
                interpolateOptionalFloatOrDouble(context.cellLiquidMassFractions, columns.surfaceLiquidFraction,
                                                 location.vertexCellIndices, location.barycentricWeights);
            const double solidCrustMask =
                (1.0 - regionalSmoothStep(moltenTemperatureLowerKelvin, moltenTemperatureUpperKelvin,
                                          surfaceTemperatureKelvin)) *
                (1.0 - regionalSmoothStep(moltenLiquidLowerFraction, moltenLiquidUpperFraction, liquidFraction));

            surfaceExplorer::detail::ResolvedHydrosphereWetBasin wetBasin{};
            if (hasHydrosphere) {
                wetBasin = surfaceExplorer::detail::resolveHydrosphereWetBasin(
                    *context.hydrosphere, location.vertexCellIndices, location.barycentricWeights, false);
            }
            const bool isDeepOceanOutlet =
                wetBasin.valid &&
                macroElevationMeters <= (wetBasin.localWaterSurfaceElevationMeters - coastalShelfEvolutionDepthMeters);
            const double glacierWeight = computeActiveRegionalGlacierWeight(processSample, surfaceTemperatureKelvin);
            const double lowstandDepth =
                wetBasin.valid ? std::max(fluvialCoastalLowstandDepthMeters * wetBasin.wetDomainWeight,
                                          glacialFjordLowstandDepthMeters * glacierWeight * wetBasin.wetDomainWeight)
                               : 0.0;
            // Explicit numerical safety floor (3 km below local macro relief) for dry/inland planets lacking an ocean.
            double effectiveBaseLevelMeters = macroElevationMeters - 3'000.0;
            if (wetBasin.valid) {
                effectiveBaseLevelMeters = isDeepOceanOutlet
                                               ? macroElevationMeters
                                               : (wetBasin.localWaterSurfaceElevationMeters - lowstandDepth);
            }

            glm::dvec3 eastUnit{1.0, 0.0, 0.0};
            glm::dvec3 northUnit{0.0, 1.0, 0.0};
            surfaceExplorer::detail::computeSphericalEastNorthAxes(unitDirection, eastUnit, northUnit);
            const RegionalNodeClimateAndStructuralForcing forcing = evaluateNodeClimateAndStructuralForcing(
                processSample, wetBasin, macroElevationMeters, solidCrustMask, glacierWeight, lowstandDepth,
                hasWaterProcess, isDeepOceanOutlet);
            const glm::dvec3 strikeRaw = static_cast<double>(processSample.principalStrikeEast) * eastUnit +
                                         static_cast<double>(processSample.principalStrikeNorth) * northUnit;
            const double strikeLength = glm::length(strikeRaw);
            const glm::dvec3 strikeUnit = strikeLength > 1.0e-6 ? (strikeRaw / strikeLength) : eastUnit;
            const glm::dvec3 flowWorld = static_cast<double>(processSample.downhillFlowEast) * eastUnit +
                                         static_cast<double>(processSample.downhillFlowNorth) * northUnit;

            const double convergenceRate = std::max<double>(0.0, processSample.signedConvergencePerSecond);
            const double damageLevel =
                std::max<double>(processSample.brittleDamage, processSample.maximumIncidentEdgeDamage);
            const double slopeLevel =
                std::max<double>(processSample.macroSlopeMagnitude, processSample.topographicReliefSlope);
            const double foldDipPotential =
                regionalSmoothStep(0.12, 0.55, damageLevel) *
                std::max(regionalSmoothStep(0.5e-16, 8.0e-16, convergenceRate),
                         0.75 * regionalSmoothStep(0.008, 0.028, processSample.topographicReliefSlope));
            const double foldDipRadians = (maximumFoldDipDegrees * (std::numbers::pi / 180.0)) * foldDipPotential;
            const double volcanicRiftGate = evaluateExtensionalIntrusionGate(
                static_cast<double>(processSample.maficVolcanicEdificeThicknessMeters +
                                    processSample.felsicVolcanicEdificeThicknessMeters),
                static_cast<double>(processSample.signedConvergencePerSecond));
            const RegionalBaseLithologyProperties baseLithology = evaluateRegionalBaseLithology(processSample);
            const double coastalHeightAboveWater =
                wetBasin.valid ? (macroElevationMeters - wetBasin.localWaterSurfaceElevationMeters) : 10'000.0;
            const double dryLandRedistributionMask =
                solidCrustMask * (isDeepOceanOutlet ? 0.0 : 1.0) *
                (wetBasin.valid ? regionalSmoothStep(0.0, 40.0, coastalHeightAboveWater) : 1.0);
            const double smoothMacroGate =
                solidCrustMask * (isDeepOceanOutlet ? 0.0 : 1.0) *
                (wetBasin.valid
                     ? (regionalSmoothStep(-coastalShelfEvolutionDepthMeters, -40.0, coastalHeightAboveWater) *
                        regionalSmoothStep(25.0, 180.0, std::abs(coastalHeightAboveWater)))
                     : 1.0);
            const double symmetryActivityGate = evaluateRegionalSymmetryActivityGate(
                solidCrustMask, isDeepOceanOutlet, static_cast<double>(processSample.closedBasinEvaporiteIndex),
                slopeLevel, forcing.tectonicUpliftRateMetersPerYear, forcing.localRunoffWeight);
            const std::size_t coarseIndex = static_cast<std::size_t>(coarseRow) * coarseMacroGridSide + coarseColumn;
            smoothElevations[coarseIndex] = static_cast<float>(smoothMacroElevationMeters);
            smoothGates[coarseIndex] = static_cast<float>(smoothMacroGate);
            coarseSamplesOut[coarseIndex] = CoarseMacroNodeSample{
                .macroElevationMeters = static_cast<float>(macroElevationMeters),
                .smoothMacroDeltaMeters = 0.0f,
                .effectiveBaseLevelMeters = static_cast<float>(effectiveBaseLevelMeters),
                .waterSurfaceElevationMeters = static_cast<float>(wetBasin.localWaterSurfaceElevationMeters),
                .wetDomainWeight = static_cast<float>(wetBasin.wetDomainWeight),
                .wetWeightSum = static_cast<float>(wetBasin.wetWeightSum),
                .surfaceTemperatureKelvin = static_cast<float>(surfaceTemperatureKelvin),
                .liquidFraction = static_cast<float>(liquidFraction),
                .solidCrustMask = static_cast<float>(solidCrustMask),
                .dryLandRedistributionMask = static_cast<float>(dryLandRedistributionMask),
                .tectonicUpliftRateMetersPerYear = static_cast<float>(forcing.tectonicUpliftRateMetersPerYear),
                .localRunoffWeight = static_cast<float>(forcing.localRunoffWeight),
                .dryMassWastingWeight = static_cast<float>(forcing.dryMassWastingWeight),
                .glacierWeight = static_cast<float>(glacierWeight),
                .baseRockErodibilityPerYear = baseLithology.baseRockErodibilityPerYear,
                .baseBedrockResistance = baseLithology.baseBedrockResistance,
                .sedimentaryStratigraphyWeight = baseLithology.sedimentaryStratigraphyWeight,
                .stratigraphyCompositionBias = baseLithology.stratigraphyCompositionBias,
                .criticalSlopeGradient = baseLithology.criticalSlopeGradient,
                .hillslopeDiffusivitySquareMetersPerYear = baseLithology.hillslopeDiffusivitySquareMetersPerYear,
                .soilMantleWeight = baseLithology.soilMantleWeight,
                .initialSoilThicknessMeters = std::max(0.0f, processSample.soilThicknessMeters),
                .symmetryActivityGate = static_cast<float>(symmetryActivityGate),
                .damageLevel = static_cast<float>(damageLevel),
                .strikeCoherence = processSample.principalStrikeCoherence,
                .foldDipRadians = static_cast<float>(foldDipRadians),
                .volcanicRiftGate = static_cast<float>(volcanicRiftGate),
                .runoffDischargeCubicMetersPerSecond = processSample.runoffDischargeCubicMetersPerSecond,
                .downhillFlowWorldX = static_cast<float>(flowWorld.x),
                .downhillFlowWorldY = static_cast<float>(flowWorld.y),
                .downhillFlowWorldZ = static_cast<float>(flowWorld.z),
                .strikeWorldX = static_cast<float>(strikeUnit.x),
                .strikeWorldY = static_cast<float>(strikeUnit.y),
                .strikeWorldZ = static_cast<float>(strikeUnit.z),
                .hasActiveVolcanism = (solidCrustMask > 0.0 &&
                                       surfaceExplorer::isConstructiveVolcanicReliefPotentiallyActive(processSample))
                                          ? std::uint8_t{1U}
                                          : std::uint8_t{0U},
            };
        }
    }
    smoothCoarseMacroElevationField(coarseMacroGridSide, smoothElevations);
    for (std::size_t index = 0U; index < coarseSamplesOut.size(); ++index) {
        coarseSamplesOut[index].smoothMacroDeltaMeters =
            smoothGates[index] * (smoothElevations[index] - coarseSamplesOut[index].macroElevationMeters);
    }
}

} // namespace derivean::engine::regionalLandscape::detail
