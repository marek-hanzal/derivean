#pragma once

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/EvaluateBrittleDiscontinuityField.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "brittle-discontinuity/schema/ShearDiscontinuityPlane.hpp"
#include "brittle-discontinuity/schema/TectonicStrainRegimeInput.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/InternalMesoscaleRegimeInterpolation.hpp"
#include "regional-landscape/fn/MesoscaleTileBlendSet.hpp"
#include "regional-landscape/fn/SolveMesoscaleStratifiedTile.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "stratigraphic-subgrid/fn/ConvertStratigraphicSubgridToMesoscale.hpp"
#include "stratigraphic-subgrid/fn/DisaggregateColumnStratigraphyWeights.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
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
    std::array<std::uint32_t, 3U> vertexCellIndices{};
    std::array<double, 3U> barycentricWeights{};
    glm::dvec3 worldUnitDirection{0.0, 1.0, 0.0};
    double macroElevationMeters = 0.0;
    double baselineElevationMeters = 0.0;
    double preErosionDatumElevationMeters = 0.0;
    double drainageAreaSquareMeters = 0.0;
    double gradientEast = 0.0;
    double gradientNorth = 0.0;
    double precipitationRateMetersPerSecond = 0.0;
    double glacierFraction = 0.0;
    double vegetationFraction = 0.0;
    double dryLandMask = 0.0;
    brittleDiscontinuity::TectonicStrainRegimeInput continuousRegime{};
};

// Samples the ~500 m RegionalLandscapeCache on a 4x coarse stride (aligned identically to mesoscaleTileApronCells=16
// and mesoscaleTileCoreCells=120 on shared tile seams) with mesoscale refinement disabled to avoid recursion,
// capturing continuous Delaunay weights, pre-incision datum, and Lagrangian tectonic regimes.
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
    regionalOnlyContext.mesoscaleFilterWidthMeters = 0.0;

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
            const double preErosionDatum = baselineElevation - std::min(0.0, regional.fluvialIncisionDeltaMeters) -
                                           std::min(0.0, regional.glacialReliefDeltaMeters);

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
            const brittleDiscontinuity::TectonicStrainRegimeInput continuousRegime =
                stratigraphicSubgrid::buildContinuousTectonicStrainRegimeFromPlanetColumns(
                    columns, &processFields.deformation, location.vertexCellIndices, location.barycentricWeights,
                    direction, baselineElevation, 0.0, solveInputs.planetSeed);

            outBridgeNodes[static_cast<std::size_t>(coarseRow) * coarseRegionalBridgeGridSide + coarseColumn] =
                CoarseRegionalBridgeNode{
                    .vertexCellIndices = location.vertexCellIndices,
                    .barycentricWeights = location.barycentricWeights,
                    .worldUnitDirection = direction,
                    .macroElevationMeters = macroElevation,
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
                    .continuousRegime = continuousRegime,
            };
        }
    }
    return anyActiveDryStratifiedCell;
}

// Collects planet-anchored 3D shell-lattice shear discontinuity planes in the Lagrangian material-origin frame.
// Maps each Lagrangian shell site back to its current Eulerian world coordinate to read continuous tectonic strain,
// then synthesizes planes in Lagrangian coordinates so faults co-rotate rigidly with moving plates with zero seams.
[[nodiscard]] inline std::vector<brittleDiscontinuity::ShearDiscontinuityPlane> collectTileGlobalDiscontinuityPlanes(
    const simulation::planetColumns::PlanetColumns& columns,
    const simulation::columnTectonics::ColumnDeformationFieldSnapshot* deformationSnapshot,
    const glm::dvec3& tileCenterWorldDirection, const glm::dvec3& tileCenterLagrangianDirection,
    double tileHalfDiagonalMeters, double planetRadiusMeters, std::uint64_t worldSeed) {
    std::vector<brittleDiscontinuity::ShearDiscontinuityPlane> planes;
    if (!columns.grid || columns.columnCount() == 0U) {
        return planes;
    }
    const double safeRadiusMeters = std::max(planetRadiusMeters, brittleDiscontinuity::minimumPlanetRadiusMeters);
    const glm::dvec3 tileLagrangianPosition = tileCenterLagrangianDirection * safeRadiusMeters;
    const std::uint64_t effectiveSeed = worldSeed != 0U ? worldSeed : brittleDiscontinuity::defaultStructuralSeed;

    const auto gatherTier = [&](double spacingMeters, std::uint64_t seedSalt, bool isMacroTier,
                                double occupancyThreshold, double supportRadiusMeters) {
        const double maximumCaptureDistance = supportRadiusMeters + tileHalfDiagonalMeters + 2'000.0;
        brittleDiscontinuity::visitStructuralShellNeighborhood(
            tileLagrangianPosition, spacingMeters, safeRadiusMeters, effectiveSeed ^ seedSalt,
            [&](const brittleDiscontinuity::StructuralShellSite& site) {
                if (brittleDiscontinuity::extractNormalizedUnitSample(site.deterministicHashBits, 48U) >
                    occupancyThreshold) {
                    return;
                }
                if (glm::length(tileLagrangianPosition - site.positionMeters) > maximumCaptureDistance) {
                    return;
                }
                const glm::dvec3 siteWorldDirection = brittleDiscontinuity::normalizeDirectionOrFallback(
                    stratigraphicSubgrid::applyMinimalSphericalRotation(
                        tileCenterLagrangianDirection, tileCenterWorldDirection, site.originUnitDirection),
                    site.originUnitDirection);
                const auto siteLocation = world::voronoiSphere::locateDelaunayBarycentric(
                    *columns.grid,
                    core::Vector3Double{siteWorldDirection.x, siteWorldDirection.y, siteWorldDirection.z});
                double siteElevation = 0.0;
                for (std::size_t corner = 0U; corner < 3U; ++corner) {
                    const std::uint32_t cellIndex = siteLocation.vertexCellIndices[corner];
                    if (cellIndex < columns.elevationMeters.size()) {
                        siteElevation += siteLocation.barycentricWeights[corner] * columns.elevationMeters[cellIndex];
                    }
                }
                brittleDiscontinuity::TectonicStrainRegimeInput siteRegime =
                    stratigraphicSubgrid::buildContinuousTectonicStrainRegimeFromPlanetColumns(
                        columns, deformationSnapshot, siteLocation.vertexCellIndices, siteLocation.barycentricWeights,
                        siteWorldDirection, siteElevation, 0.0, effectiveSeed);
                siteRegime.crustMaterialOriginDirection = site.originUnitDirection;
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

} // namespace derivean::engine::regionalLandscape::detail
