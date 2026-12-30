#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodBaseOverlay.hpp"
#include "surface-flow-patch/fn/BuildWorldSurfaceFlowTileGraph.hpp"
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow-patch/fn/InitializeAmbientOceanWaves.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/PopulateLocalSurfaceFlowPatchCells.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <map>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

void initializeLocalSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const planetRun::Snapshot& planetSnapshot, glm::dvec3 centerDirectionUnit,
    const simulation::time::SimulationClock& initialClock,
    std::shared_ptr<const simulation::surfaceFlow::SurfaceFlowGraph> sharedGraph, std::uint64_t explicitPatchRevision,
    bool publishInitialSnapshot, bool populateBaseOverlay,
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler* sharedElevationSampler, core::WorkQueue* workQueue,
    bool initializeWithAmbientOceanWaves, bool allowDryScaffoldInitialization, std::stop_token cancellation) {
    resetPatchToInactive(patch);
    if (cancellation.stop_requested()) {
        return;
    }
    const auto* columns = planetSnapshot.columns();
    if (columns == nullptr || !columns->grid) {
        return;
    }

    const auto& grid = *columns->grid;
    const double radiusMeters = planetSnapshot.reference.meanSurfaceRadiusMeters;
    const double directionLength = glm::length(centerDirectionUnit);
    if (grid.totalCellCount == 0U || !std::isfinite(radiusMeters) || !(radiusMeters > 0.0) ||
        !std::isfinite(directionLength) || !(directionLength > 0.0)) {
        return;
    }

    const std::uint32_t side = defaultLocalFlowGridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    const double spacing = defaultLocalFlowCellSpacingMeters;
    const double tileStrideMeters = static_cast<double>(side) * spacing;
    const double halfExtent = 0.5 * tileStrideMeters;
    const bool isCanonicalWorldTile = patch.tileKey.sourceRunIdentity != 0U;

    patch.planetSeed = planetSnapshot.planetSeed;
    patch.sourceRunIdentity = planetSnapshot.runIdentity;
    patch.sourceMatterRevision = columns->revision;
    patch.planetRadiusMeters = radiusMeters;
    const bool atmosphereActive = columns->parameters.enableAtmosphere &&
                                  std::isfinite(columns->atmosphere.surfacePressurePascals) &&
                                  columns->atmosphere.surfacePressurePascals > 0.0;
    patch.greenhouseBlanketingFactor =
        (atmosphereActive && std::isfinite(columns->atmosphere.greenhouseBlanketingFactor))
            ? std::max(columns->atmosphere.greenhouseBlanketingFactor, 1.0)
            : 1.0;
    simulation::astronomy::PlanetaryOrbitConfiguration patchOrbit =
        simulation::astronomy::makeInitialOrbitConfiguration();
    if (std::isfinite(columns->parameters.presentSolarConstantWattsPerSquareMeter)) {
        const double solarConstant = std::max(0.0, columns->parameters.presentSolarConstantWattsPerSquareMeter);
        patchOrbit.presentSolarConstantWattsPerSquareMeter = solarConstant;
        patchOrbit.enableSolarInsolation = solarConstant > 0.0;
    }
    patchOrbit.astronomySeed = planetSnapshot.planetSeed != 0U ? planetSnapshot.planetSeed : columns->parameters.seed;
    patch.orbitConfiguration = patchOrbit;
    patch.gridSideCells = side;
    patch.cellSpacingMeters = spacing;
    patch.edgeBlendMarginMeters = defaultLocalFlowEdgeBlendMarginMeters;
    patch.usesCubeFaceLattice = isCanonicalWorldTile;
    patch.centerDirectionUnit = centerDirectionUnit / directionLength;
    if (isCanonicalWorldTile) {
        buildCanonicalWorldTileTangentFrame(patch.tileKey, patch.centerDirectionUnit, patch.eastAxisUnit,
                                            patch.southAxisUnit);
    } else {
        buildCanonicalLocalTangentFrame(patch.centerDirectionUnit, patch.eastAxisUnit, patch.southAxisUnit);
    }

    std::vector<std::uint32_t> overlappingColumns;
    collectOverlappingPatchColumns(grid, patch, overlappingColumns);
    if (overlappingColumns.empty()) {
        return;
    }

    std::map<std::uint32_t, AuthoritativeFlowColumnData> columnCache;
    bool anyOverlappingLiquid = false;
    for (const std::uint32_t columnIndex : overlappingColumns) {
        auto iterator = columnCache.find(columnIndex);
        if (iterator == columnCache.end()) {
            iterator =
                columnCache.emplace(columnIndex, readAuthoritativeFlowColumnData(planetSnapshot, columnIndex)).first;
        }
        if (!iterator->second.valid) {
            return;
        }
        anyOverlappingLiquid = anyOverlappingLiquid || (iterator->second.availableLiquidDepthMeters > 0.0);
    }
    surfaceExplorer::UnifiedAuthoritativeElevationSampler ownedElevationSampler{};
    const auto& authoritativeElevation =
        sharedElevationSampler != nullptr
            ? *sharedElevationSampler
            : (ownedElevationSampler = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(planetSnapshot));
    if (!allowDryScaffoldInitialization && !anyOverlappingLiquid && overlappingColumns.size() == 3U) {
        return;
    }

    if (isCanonicalWorldTile) {
        auto builtWorldGraph = buildWorldSurfaceFlowTileGraph(patch.tileKey, side, radiusMeters, tileStrideMeters);
        if (!builtWorldGraph) {
            return;
        }
        patch.sharedGraph =
            std::make_shared<const simulation::surfaceFlow::SurfaceFlowGraph>(std::move(*builtWorldGraph));
    } else if (sharedGraph && sharedGraph->cellAreasSquareMeters.size() == cellCount) {
        patch.sharedGraph = std::move(sharedGraph);
    } else if (!patch.sharedGraph || patch.sharedGraph->cellAreasSquareMeters.size() != cellCount) {
        auto builtGraph = simulation::surfaceFlow::buildRegularGridSurfaceFlowGraph(side, side, spacing);
        if (!builtGraph) {
            return;
        }
        patch.sharedGraph = std::make_shared<const simulation::surfaceFlow::SurfaceFlowGraph>(std::move(*builtGraph));
    }

    if (!populateInitialLocalSurfaceFlowPatchCells(patch, planetSnapshot, authoritativeElevation, columnCache,
                                                   isCanonicalWorldTile, tileStrideMeters, halfExtent,
                                                   allowDryScaffoldInitialization, cancellation)) {
        return;
    }

    patch.completedCanonicalSubsteps = 0U;
    patch.lastSimulationClock = initialClock;
    const bool isWaterFluid = patch.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water;
    patch.solverConfiguration = simulation::surfaceFlow::SurfaceFlowConfiguration{
        .minimumSurfaceThermalSkinMeters = simulation::surfaceFlow::defaultSurfaceThermalSkinMeters,
        .conjugateGradientRelativeTolerance = 1.0e-9,
        .maximumConjugateGradientIterations = 128U,
        .freeSurfaceImplicitnessTheta = isWaterFluid ? 0.51 : 1.0,
        .enableThermalEvolution = !isWaterFluid,
        .enablePhaseExchange = !isWaterFluid,
        .coolDryBedSurface = !isWaterFluid,
    };
    initializePatchPlanetaryEdgeDischarges(patch, initialClock);
    if (isWaterFluid && patch.enableOpenBoundaryOceanWaves && patch.oceanWaveForcing.valid &&
        initializeWithAmbientOceanWaves) {
        initializePatchAmbientOceanWaves(patch);
    }
    applyPatchAstronomicalForcing(patch, initialClock);

    patch.hasActiveMobileFlow = patch.wetCellCount > 0U;
    if (patch.hasActiveMobileFlow) {
        patch.quiescentAmbientReference = buildQuiescentAmbientOceanReference(patch);
    }
    markCommittedTileStateDigest(patch);
    if (isCanonicalWorldTile && populateBaseOverlay && patch.hasActiveMobileFlow) {
        static_cast<void>(populateNeighborhoodBaseOverlay(patch, planetSnapshot, columnCache, &authoritativeElevation,
                                                          workQueue, cancellation));
        if (cancellation.stop_requested()) {
            resetPatchToInactive(patch);
            return;
        }
    }
    if (publishInitialSnapshot && patch.hasActiveMobileFlow) {
        patch.snapshot = publishLocalSurfaceFlowSnapshot(patch, explicitPatchRevision);
    }
}

} // namespace derivean::engine::surfaceFlowPatch
