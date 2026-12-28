#pragma once

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/EvaluateBrittleDiscontinuityField.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "brittle-discontinuity/schema/ShearDiscontinuityPlane.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/MesoscaleTileBlendSet.hpp"
#include "regional-landscape/fn/SolveMesoscaleStratifiedTile.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "stratigraphic-subgrid/fn/ConvertStratigraphicSubgridToMesoscale.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::regionalLandscape::detail {

inline constexpr std::uint32_t coarseRegionalBridgeStride = 4U;
inline constexpr std::uint32_t coarseRegionalBridgeGridSide = (mesoscaleTileGridSide / coarseRegionalBridgeStride) + 1U;

struct CoarseRegionalBridgeNode {
    double baselineElevationMeters = 0.0;
    double preErosionDatumElevationMeters = 0.0;
    double drainageAreaSquareMeters = 0.0;
    double gradientEast = 0.0;
    double gradientNorth = 0.0;
    double precipitationRateMetersPerSecond = 0.0;
    double glacierFraction = 0.0;
    double vegetationFraction = 0.0;
    double dryLandMask = 0.0;
};

[[nodiscard]] inline double interpolateBridgeBilinear(double zeroZero, double oneZero, double zeroOne, double oneOne,
                                                      double fractionU, double fractionV) noexcept {
    const double lowerEdge = zeroZero + fractionU * (oneZero - zeroZero);
    const double upperEdge = zeroOne + fractionU * (oneOne - zeroOne);
    return lowerEdge + fractionV * (upperEdge - lowerEdge);
}

// Samples the ~500 m RegionalLandscapeCache on a 4x coarse stride (with mesoscale refinement disabled to avoid
// recursion) and returns false when the tile contains no solid subaerial stratified columns.
[[nodiscard]] inline bool sampleCoarseRegionalBridgeGrid(const RegionalLandscapeTileKey& tileKey,
                                                         const MesoscaleTileSolveInputs& solveInputs,
                                                         std::vector<CoarseRegionalBridgeNode>& outBridgeNodes) {
    const auto& grid = *solveInputs.grid;
    const auto& columns = *solveInputs.sourceColumns;
    const auto& context = *solveInputs.queryContext;
    const auto& processFields = *context.processFields;

    RegionalLandscapeQueryContext regionalOnlyContext = context;
    regionalOnlyContext.enableMesoscaleStratifiedRefinement = false;
    regionalOnlyContext.filterWidthMeters = 0.0;

    outBridgeNodes.resize(static_cast<std::size_t>(coarseRegionalBridgeGridSide) *
                          static_cast<std::size_t>(coarseRegionalBridgeGridSide));
    const bool hasHydrosphere = context.hasAuthoritativeSurfaceWater && context.hydrosphere != nullptr &&
                                context.hydrosphere->cellWaterDepthMeters.size() == grid.totalCellCount &&
                                context.hydrosphere->cellWaterSurfaceElevationMeters.size() == grid.totalCellCount;
    bool anyActiveDryStratifiedCell = false;
    std::uint32_t hintTriangle = std::numeric_limits<std::uint32_t>::max();

    for (std::uint32_t coarseRow = 0U; coarseRow < coarseRegionalBridgeGridSide; ++coarseRow) {
        const std::uint32_t gridRow = std::min(coarseRow * coarseRegionalBridgeStride, mesoscaleTileGridSide - 1U);
        for (std::uint32_t coarseColumn = 0U; coarseColumn < coarseRegionalBridgeGridSide; ++coarseColumn) {
            const std::uint32_t gridColumn =
                std::min(coarseColumn * coarseRegionalBridgeStride, mesoscaleTileGridSide - 1U);
            const glm::dvec3 direction =
                mesoscaleTileGridNodeToUnitDirection(tileKey, solveInputs.mesoscaleTilesPerCubeFace,
                                                     static_cast<double>(gridColumn), static_cast<double>(gridRow));
            const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                grid, core::Vector3Double{direction.x, direction.y, direction.z}, hintTriangle);
            double macroElevation = 0.0;
            double temperatureKelvin = 0.0;
            double liquidFraction = 0.0;
            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                const std::uint32_t cellIndex = location.vertexCellIndices[corner];
                const double weight = location.barycentricWeights[corner];
                macroElevation += weight * columns.elevationMeters[cellIndex];
                temperatureKelvin += weight * columns.surfaceTemperatureKelvin[cellIndex];
                if (cellIndex < context.cellLiquidMassFractions.size()) {
                    liquidFraction += weight * static_cast<double>(context.cellLiquidMassFractions[cellIndex]);
                }
            }
            const RegionalLandscapeSample regional = solveInputs.regionalCache->sample(direction, regionalOnlyContext);
            const double baselineElevation = macroElevation + regional.elevationDeltaMeters;
            const double preErosionDatum = baselineElevation - std::min(0.0, regional.fluvialIncisionDeltaMeters);

            bool isSubmerged = false;
            if (hasHydrosphere) {
                const auto wetBasin = surfaceExplorer::detail::resolveHydrosphereWetBasin(
                    *context.hydrosphere, location.vertexCellIndices, location.barycentricWeights, false);
                if (wetBasin.valid && baselineElevation < wetBasin.localWaterSurfaceElevationMeters) {
                    isSubmerged = true;
                }
            }
            if (!isSubmerged && regional.hasLakeSurface && baselineElevation < regional.lakeSurfaceElevationMeters) {
                isSubmerged = true;
            }
            const bool isSolid = temperatureKelvin < moltenTemperatureLowerKelvin &&
                                 liquidFraction < moltenLiquidUpperFraction &&
                                 location.nearestCellIndex < columns.stratigraphy.activeUnitCount.size() &&
                                 columns.stratigraphy.activeUnitCount[location.nearestCellIndex] > 0U;
            if (isSolid && !isSubmerged) {
                anyActiveDryStratifiedCell = true;
            }

            const auto processPoint = surfaceExplorer::interpolateSurfaceProcessPoint(
                processFields, context.cellPlasticDamages, location.vertexCellIndices, location.barycentricWeights,
                false);
            const double drainageArea =
                regional.drainageAreaLog > 0.0f ? std::pow(10.0, static_cast<double>(regional.drainageAreaLog)) : 0.0;
            const double precipitation = (context.hasAuthoritativeSurfaceWater || processFields.hasSurfaceHydrosphere)
                                             ? std::max<double>(0.0, processPoint.grossPrecipitationMetersPerSecond)
                                             : 0.0;

            outBridgeNodes[static_cast<std::size_t>(coarseRow) * coarseRegionalBridgeGridSide + coarseColumn] =
                CoarseRegionalBridgeNode{
                    .baselineElevationMeters = baselineElevation,
                    .preErosionDatumElevationMeters = preErosionDatum,
                    .drainageAreaSquareMeters = drainageArea,
                    .gradientEast =
                        regional.gradientEastNorth.x + static_cast<double>(processPoint.topographicGradientEast),
                    .gradientNorth =
                        regional.gradientEastNorth.y + static_cast<double>(processPoint.topographicGradientNorth),
                    .precipitationRateMetersPerSecond = precipitation,
                    .glacierFraction = std::clamp<double>(processPoint.equilibriumGlacierFraction, 0.0, 1.0),
                    .vegetationFraction =
                        std::clamp<double>(processPoint.vegetationBiomassKilogramsPerSquareMeter / 10.0, 0.0, 1.0),
                    .dryLandMask = (isSolid && !isSubmerged) ? 1.0 : 0.0,
            };
        }
    }
    return anyActiveDryStratifiedCell;
}

// Collects planet-anchored 3D shell-lattice shear discontinuity planes overlapping the tile.
// Synthesizes each plane strictly from the regime evaluated at site.originUnitDirection so adjacent tiles synthesize
// bit-identical discontinuity planes with zero tile-center dependence.
[[nodiscard]] inline std::vector<brittleDiscontinuity::ShearDiscontinuityPlane> collectTileGlobalDiscontinuityPlanes(
    const simulation::planetColumns::PlanetColumns& columns,
    const simulation::columnTectonics::ColumnDeformationFieldSnapshot* deformationSnapshot,
    const glm::dvec3& tileCenterDirection, double tileHalfDiagonalMeters, double planetRadiusMeters,
    std::uint64_t worldSeed) {
    std::vector<brittleDiscontinuity::ShearDiscontinuityPlane> planes;
    if (!columns.grid || columns.columnCount() == 0U) {
        return planes;
    }
    const double safeRadiusMeters = std::max(planetRadiusMeters, brittleDiscontinuity::minimumPlanetRadiusMeters);
    const glm::dvec3 tileCenterPosition = tileCenterDirection * safeRadiusMeters;
    const std::uint64_t effectiveSeed = worldSeed != 0U ? worldSeed : brittleDiscontinuity::defaultStructuralSeed;

    const auto gatherTier = [&](double latticeSpacingMeters, std::uint64_t seedSalt, bool isMacroTier,
                                double occupancyThreshold, double supportCutoffRadiusMeters) {
        const double maximumCaptureDistance = supportCutoffRadiusMeters + tileHalfDiagonalMeters;
        brittleDiscontinuity::visitStructuralShellNeighborhood(
            tileCenterPosition, latticeSpacingMeters, safeRadiusMeters, effectiveSeed ^ seedSalt,
            [&](const brittleDiscontinuity::StructuralShellSite& site) {
                if (brittleDiscontinuity::extractNormalizedUnitSample(site.deterministicHashBits, 48U) >
                    occupancyThreshold) {
                    return;
                }
                if (glm::length(tileCenterPosition - site.positionMeters) > maximumCaptureDistance) {
                    return;
                }
                const std::uint32_t siteColumnIndex = world::voronoiSphere::locateVoronoiCell(
                    *columns.grid, core::Vector3Double{site.originUnitDirection.x, site.originUnitDirection.y,
                                                       site.originUnitDirection.z});
                const double siteElevation =
                    siteColumnIndex < columns.elevationMeters.size() ? columns.elevationMeters[siteColumnIndex] : 0.0;
                const brittleDiscontinuity::TectonicStrainRegimeInput siteRegime =
                    stratigraphicSubgrid::buildTectonicStrainRegimeFromPlanetColumns(
                        columns, deformationSnapshot, siteColumnIndex, site.originUnitDirection, siteElevation,
                        siteElevation, effectiveSeed);
                const double strainMagnitude = std::hypot(siteRegime.signedHorizontalConvergencePerSecond /
                                                              brittleDiscontinuity::referenceConvergenceRatePerSecond,
                                                          std::max(0.0, siteRegime.shearStrainRatePerSecond) /
                                                              brittleDiscontinuity::referenceShearStrainRatePerSecond);
                if (!(siteRegime.brittleDamageFraction > 0.08 && strainMagnitude > 0.05)) {
                    return;
                }
                const brittleDiscontinuity::ShearDiscontinuityPlane synthesized =
                    brittleDiscontinuity::synthesizeShellDiscontinuityPlane(site, siteRegime, isMacroTier);
                if (std::abs(synthesized.dipSlipMeters) > 1.0e-5 || std::abs(synthesized.strikeSlipMeters) > 1.0e-5 ||
                    synthesized.crushedZonePeakDamageFraction > 1.0e-5) {
                    planes.push_back(synthesized);
                }
            });
    };

    gatherTier(brittleDiscontinuity::macroShearLatticeSpacingMeters, brittleDiscontinuity::macroShearLatticeSeedSalt,
               true, 0.48, brittleDiscontinuity::macroShearSupportRadiusMeters);
    gatherTier(brittleDiscontinuity::mesoShearLatticeSpacingMeters, brittleDiscontinuity::mesoShearLatticeSeedSalt,
               false, 0.36, brittleDiscontinuity::mesoShearSupportRadiusMeters);
    return planes;
}

[[nodiscard]] inline double computeMesoscalePerimeterInflowDischarge(
    std::uint32_t rowIndex, std::uint32_t columnIndex, double drainageAreaSquareMeters, double regionalCellArea,
    double precipitationRateMetersPerSecond, double widthTransferRatio, double gradientEast, double gradientNorth,
    const glm::dvec3& geographicEastUnit, const glm::dvec3& geographicNorthUnit, const glm::dvec3& tileAxisU,
    const glm::dvec3& tileAxisV) noexcept {
    const bool isInnerPerimeter = rowIndex > 0U && rowIndex + 1U < mesoscaleTileGridSide && columnIndex > 0U &&
                                  columnIndex + 1U < mesoscaleTileGridSide &&
                                  (rowIndex == 1U || rowIndex + 2U == mesoscaleTileGridSide || columnIndex == 1U ||
                                   columnIndex + 2U == mesoscaleTileGridSide);
    if (!isInnerPerimeter || !(precipitationRateMetersPerSecond > 0.0) ||
        !(drainageAreaSquareMeters > 2.0 * regionalCellArea)) {
        return 0.0;
    }
    const glm::dvec3 downhillDirection = -(gradientEast * geographicEastUnit + gradientNorth * geographicNorthUnit);
    const double downhillLength = glm::length(downhillDirection);
    if (!(downhillLength > 1.0e-7)) {
        return 0.0;
    }
    glm::dvec3 inwardNormal{0.0, 0.0, 0.0};
    if (columnIndex == 1U) {
        inwardNormal += tileAxisU;
    } else if (columnIndex + 2U == mesoscaleTileGridSide) {
        inwardNormal -= tileAxisU;
    }
    if (rowIndex == 1U) {
        inwardNormal += tileAxisV;
    } else if (rowIndex + 2U == mesoscaleTileGridSide) {
        inwardNormal -= tileAxisV;
    }
    const double inwardLength = glm::length(inwardNormal);
    const double alignment =
        inwardLength > 0.0 ? glm::dot(downhillDirection / downhillLength, inwardNormal / inwardLength) : 0.0;
    return alignment > 0.15
               ? std::min(alignment * drainageAreaSquareMeters * precipitationRateMetersPerSecond * widthTransferRatio,
                          250.0)
               : 0.0;
}

} // namespace derivean::engine::regionalLandscape::detail
