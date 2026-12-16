#pragma once

#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "regional-crust-cascade/fn/EvaluateRegionalCrustCascade.hpp"
#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/service/RegionalCrustCascadeCache.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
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
// samplePlanetarySurfaceWithHint(PlanetarySurfaceRelief, ...) for a committed Snapshot (including Stage A + Stage B
// regional continuum cascade). Used by LocalSurfaceFlowPatch, neighborhood overlays, and Atlas POIs (0.000000 m unity).
struct UnifiedAuthoritativeElevationSampler {
    const planetRun::Snapshot* snapshot = nullptr;
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface = nullptr;
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> surfaceGrid;
    std::shared_ptr<const simulation::sphericalMultigrid::MantleToSurfaceGridMapping> mantleMapping;
    std::shared_ptr<const simulation::crustalImpacts::ImpactCraterSpatialIndex> impactSpatialIndex;
    mutable std::shared_ptr<regionalCrustCascade::RegionalCrustCascadeCache> regionalCascadeCache;
    simulation::crustalSurface::SpeciesPropertyLookup speciesLookup{};
    SpeciesOpticalLookup opticalLookup{};
    double meanSurfaceRadiusMeters = 0.0;
    double characteristicCellSpacingMeters = 0.0;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    bool hasPlasticDamage = false;
    bool isUniformElevation = true;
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
        sampler.sourceRunIdentity = planetSnapshot.runIdentity;
        sampler.sourceMatterRevision = matter.fields ? matter.fields->revision : 0U;

        if (const auto cachedRelief = acquireAuthoritativeCrustalReliefData(planetSnapshot);
            cachedRelief && cachedRelief->usesCrustalSurfaceGrid && cachedRelief->surfaceGrid == sampler.surfaceGrid) {
            sampler.impactSpatialIndex = cachedRelief->impactSpatialIndex;
        } else {
            auto builtIndex = std::make_shared<const simulation::crustalImpacts::ImpactCraterSpatialIndex>(
                simulation::crustalImpacts::buildImpactCraterSpatialIndex(
                    *sampler.surfaceGrid, sampler.meanSurfaceRadiusMeters, crustal->impactCatalog));
            if (builtIndex->hasAnyActiveCraters) {
                sampler.impactSpatialIndex = std::move(builtIndex);
            }
        }

        // Match refreshPlanetarySurfaceReliefBounds flags identically so uniform/damage branches align bitwise.
        sampler.hasPlasticDamage = std::ranges::any_of(crustal->plasticDamage, [](float damage) noexcept {
            return std::isfinite(damage) && damage > 0.0f;
        });
        std::int32_t firstLayer = 0;
        bool uniformLayers = !sampler.impactSpatialIndex;
        for (std::uint32_t cellIndex = 0U; uniformLayers && cellIndex < crustal->cellCount; ++cellIndex) {
            const float rawElevation = crustal->surfaceElevationMeters[cellIndex];
            const std::int32_t layer =
                makeSurfaceVoxelColumn(std::isfinite(rawElevation) ? static_cast<double>(rawElevation) : 0.0).topLayer;
            if (cellIndex == 0U) {
                firstLayer = layer;
            } else if (layer != firstLayer) {
                uniformLayers = false;
            }
        }
        sampler.isUniformElevation = uniformLayers;
        if (!sampler.isUniformElevation) {
            sampler.regionalCascadeCache = std::make_shared<regionalCrustCascade::RegionalCrustCascadeCache>();
        }
        sampler.active = true;
        return sampler;
    }

    [[nodiscard]] double sampleElevationMeters(glm::dvec3 unitDirection, std::uint32_t& triangleHintInOut,
                                               double* surfaceSkinTemperatureKelvinOut = nullptr) const noexcept {
        if (!active) {
            if (surfaceSkinTemperatureKelvinOut != nullptr) {
                *surfaceSkinTemperatureKelvinOut = 0.0;
            }
            return 0.0;
        }
        const core::Vector3Double direction{unitDirection.x, unitDirection.y, unitDirection.z};
        const auto location =
            world::voronoiSphere::locateDelaunayBarycentricWithHint(*surfaceGrid, direction, triangleHintInOut);

        const auto interpolateSurfaceSkinKelvin = [&]() noexcept {
            double skinKelvin = 0.0;
            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                const std::uint32_t cellIndex = location.vertexCellIndices[corner];
                const double cellSkin =
                    (cellIndex < crustalSurface->surfaceSkinTemperatureKelvin.size() &&
                     std::isfinite(crustalSurface->surfaceSkinTemperatureKelvin[cellIndex]) &&
                     crustalSurface->surfaceSkinTemperatureKelvin[cellIndex] > 0.0f)
                        ? static_cast<double>(crustalSurface->surfaceSkinTemperatureKelvin[cellIndex])
                        : 0.0;
                skinKelvin += location.barycentricWeights[corner] * cellSkin;
            }
            return skinKelvin;
        };

        if (!isUniformElevation && regionalCascadeCache != nullptr) {
            const regionalCrustCascade::RegionalCrustSourceView sourceView{
                .surfaceGrid = surfaceGrid.get(),
                .crustalSurface = crustalSurface,
                .impactCatalog = impactSpatialIndex ? &crustalSurface->impactCatalog : nullptr,
                .impactSpatialIndex = impactSpatialIndex.get(),
                .speciesLookup = &speciesLookup,
                .opticalLookup = &opticalLookup,
                .planetRadiusMeters = meanSurfaceRadiusMeters,
                .characteristicCellSpacingMeters = characteristicCellSpacingMeters,
                .sourceRunIdentity = sourceRunIdentity,
                .sourceMatterRevision = sourceMatterRevision,
                .sourceCrustalSurfaceRevision = crustalSurface->revision,
                .hasPlasticDamage = hasPlasticDamage,
                .hasStratigraphy = true,
                .usesCrustalSurfaceGrid = true,
            };
            const auto cascadeSample = regionalCrustCascade::sampleRegionalCascadeStage(
                *regionalCascadeCache, sourceView, direction,
                regionalCrustCascade::RegionalCrustTileStage::StageBMicro);
            if (cascadeSample.valid && !cascadeSample.isTriviallyFlat) {
                if (surfaceSkinTemperatureKelvinOut != nullptr) {
                    *surfaceSkinTemperatureKelvinOut =
                        std::max(interpolateSurfaceSkinKelvin(),
                                 static_cast<double>(cascadeSample.radiantTemperatureOverrideKelvin));
                }
                return cascadeSample.elevationMeters;
            }
        }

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
            vertexSlopes, vertexStratigraphy, location.barycentricWeights, characteristicCellSpacingMeters,
            hasPlasticDamage, true, static_cast<float>(interpolatedTemperatureKelvin),
            opticalLookup.fallbackMatteAlbedoRgb, impactSpatialIndex ? &crustalSurface->impactCatalog : nullptr,
            impactSpatialIndex.get());
        if (surfaceSkinTemperatureKelvinOut != nullptr) {
            *surfaceSkinTemperatureKelvinOut = static_cast<double>(evaluated.effectiveTemperatureKelvin);
        }
        return evaluated.elevationMeters;
    }
};

} // namespace derivean::engine::surfaceExplorer
