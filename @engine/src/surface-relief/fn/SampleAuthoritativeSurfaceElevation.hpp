#pragma once

#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
#include "surface-relief/fn/EvaluateUnifiedCrustalPoint.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>
#include <numbers>

namespace derivean::engine::surfaceExplorer {

// Zero-drift single-point evaluator returning the BITWISE EXACT SAME continuous elevation as
// samplePlanetarySurfaceWithHint(PlanetarySurfaceRelief, ...) for a committed Snapshot.
// Used by LocalSurfaceFlowPatch initialization, neighborhood base overlays, and Atlas POIs so 3D rendering,
// GPU clipmaps, explorer, Jolt collision, local fluid beds, and Atlas sample identical terrain everywhere.
struct UnifiedAuthoritativeElevationSampler {
    const planetRun::Snapshot* snapshot = nullptr;
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface = nullptr;
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> surfaceGrid;
    std::shared_ptr<const simulation::sphericalMultigrid::MantleToSurfaceGridMapping> mantleMapping;
    std::shared_ptr<const simulation::crustalImpacts::ImpactCraterSpatialIndex> impactSpatialIndex;
    simulation::crustalSurface::SpeciesPropertyLookup speciesLookup{};
    SpeciesOpticalLookup opticalLookup{};
    double meanSurfaceRadiusMeters = 0.0;
    double characteristicCellSpacingMeters = 0.0;
    bool active = false;

    [[nodiscard]] static UnifiedAuthoritativeElevationSampler create(const planetRun::Snapshot& planetSnapshot) {
        UnifiedAuthoritativeElevationSampler sampler{};
        if (!hasUsableCrustalSurfaceState(planetSnapshot)) {
            return sampler;
        }
        const auto* crustal = findAuthoritativeCrustalSurfaceState(planetSnapshot);
        const auto& matter = *planetSnapshot.sample->matter;
        const auto hierarchy = simulation::sphericalMultigrid::acquireSphericalGridHierarchy(crustal->subdivisionLevel);
        const auto mapping = simulation::sphericalMultigrid::acquireMantleToSurfaceGridMapping(
            crustal->mantleSubdivisionLevel, crustal->subdivisionLevel);
        if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty() ||
            hierarchy->gridsByLevel.back()->totalCellCount != crustal->cellCount ||
            mapping->surfaceCellCount != crustal->cellCount ||
            mapping->mantleColumnCount != matter.grid->totalCellCount) {
            return sampler;
        }
        const auto componentLaws = simulation::thermodynamics::defaultComponentLaws();
        sampler.snapshot = &planetSnapshot;
        sampler.crustalSurface = crustal;
        sampler.surfaceGrid = hierarchy->gridsByLevel.back();
        sampler.mantleMapping = mapping;
        sampler.speciesLookup = simulation::crustalSurface::buildSpeciesPropertyLookup(componentLaws);
        sampler.opticalLookup = buildSpeciesOpticalLookup(componentLaws);
        sampler.meanSurfaceRadiusMeters = matter.reference.meanSurfaceRadiusMeters;
        sampler.characteristicCellSpacingMeters =
            sampler.meanSurfaceRadiusMeters *
            std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(crustal->cellCount));
        auto builtIndex = std::make_shared<const simulation::crustalImpacts::ImpactCraterSpatialIndex>(
            simulation::crustalImpacts::buildImpactCraterSpatialIndex(
                *sampler.surfaceGrid, sampler.meanSurfaceRadiusMeters, crustal->impactCatalog));
        if (builtIndex->hasAnyActiveCraters) {
            sampler.impactSpatialIndex = std::move(builtIndex);
        }
        sampler.active = true;
        return sampler;
    }

    [[nodiscard]] double sampleElevationMeters(glm::dvec3 unitDirection,
                                               std::uint32_t& triangleHintInOut) const noexcept {
        if (!active) {
            return 0.0;
        }
        const core::Vector3Double direction{unitDirection.x, unitDirection.y, unitDirection.z};
        const auto location =
            world::voronoiSphere::locateDelaunayBarycentricWithHint(*surfaceGrid, direction, triangleHintInOut);

        std::array<double, 3U> vertexElevations{};
        std::array<double, 3U> vertexDamages{};
        std::array<double, 3U> vertexHorizons{};
        std::array<double, 3U> vertexSlopes{};
        std::array<CellStratigraphySummary, 3U> vertexStratigraphy{};
        double interpolatedTemperatureKelvin = 0.0;

        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const std::uint32_t cellIndex = location.vertexCellIndices[corner];
            const auto cellSummary = extractSingleCrustalCellReliefSummary(
                *crustalSurface, *surfaceGrid, speciesLookup, opticalLookup, meanSurfaceRadiusMeters, cellIndex);
            vertexElevations[corner] = cellSummary.elevationMeters;
            vertexDamages[corner] = static_cast<double>(cellSummary.plasticDamage);
            vertexHorizons[corner] = cellSummary.horizonElevationMeters;
            vertexSlopes[corner] = static_cast<double>(cellSummary.slopeMagnitude);
            vertexStratigraphy[corner] = cellSummary.stratigraphy;
            interpolatedTemperatureKelvin += location.barycentricWeights[corner] * cellSummary.skinTemperatureKelvin;
        }

        const auto evaluated = evaluateUnifiedCrustalSurfacePoint(
            *surfaceGrid, direction, location.nearestCellIndex, vertexElevations, vertexDamages, vertexHorizons,
            vertexSlopes, vertexStratigraphy, location.barycentricWeights, characteristicCellSpacingMeters, true, true,
            static_cast<float>(interpolatedTemperatureKelvin), opticalLookup.fallbackMatteAlbedoRgb,
            impactSpatialIndex ? &crustalSurface->impactCatalog : nullptr, impactSpatialIndex.get());
        return evaluated.elevationMeters;
    }
};

} // namespace derivean::engine::surfaceExplorer
