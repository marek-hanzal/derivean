#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-relief/fn/ApplyAuthoritativeImpactCraterOverlay.hpp"
#include "surface-relief/fn/ApplyLocalFlowOverlayToSurfaceSample.hpp"
#include "surface-relief/fn/ApplyRawHydrosphereSurfaceOverlay.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <limits>
#include <memory>

namespace derivean::engine::surfaceExplorer {

// Zero-drift single-point evaluator reading raw Delaunay-interpolated 2D column elevations, authoritative
// @simulation impact craters, raw SCVT hydrosphere, and clean DayTime live deltas.
struct UnifiedAuthoritativeElevationSampler {
    const planetRun::Snapshot* snapshot = nullptr;
    std::shared_ptr<const AuthoritativeCrustalReliefData> cachedRelief;
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> surfaceGrid;
    std::shared_ptr<const surfaceBolides::LiveBolideCraterLedger> liveBolideCraters;
    std::shared_ptr<const seismicMechanics::LiveSeismicLedger> liveSeismicEdits;
    double meanSurfaceRadiusMeters = 0.0;
    bool active = false;

    [[nodiscard]] static UnifiedAuthoritativeElevationSampler create(const planetRun::Snapshot& planetSnapshot) {
        UnifiedAuthoritativeElevationSampler sampler{};
        const auto extracted = acquireAuthoritativeCrustalReliefData(planetSnapshot);
        if (!extracted || !extracted->relief.grid || extracted->relief.grid->totalCellCount == 0U) {
            return sampler;
        }
        sampler.snapshot = &planetSnapshot;
        sampler.cachedRelief = extracted;
        sampler.surfaceGrid = extracted->relief.grid;
        sampler.meanSurfaceRadiusMeters = extracted->relief.referenceRadiusMeters;
        sampler.active = true;
        return sampler;
    }

    [[nodiscard]] double sampleElevationMeters(
        glm::dvec3 surfaceDirectionUnit, std::uint32_t& hintTriangleIndex,
        double* surfaceSkinTemperatureKelvinOut = nullptr, glm::vec3* matteAlbedoRgbOut = nullptr,
        OceanAndSeaIceSurfaceDecomposition* oceanDecompositionOut = nullptr) const noexcept {
        if (oceanDecompositionOut != nullptr) {
            *oceanDecompositionOut = {};
        }
        if (!active || !cachedRelief || !surfaceGrid) {
            if (surfaceSkinTemperatureKelvinOut != nullptr) {
                *surfaceSkinTemperatureKelvinOut = 0.0;
            }
            if (matteAlbedoRgbOut != nullptr) {
                *matteAlbedoRgbOut = defaultMatteSurfaceAlbedoRgb;
            }
            return 0.0;
        }

        const PlanetarySurfaceRelief& relief = cachedRelief->relief;
        const core::Vector3Double direction{surfaceDirectionUnit.x, surfaceDirectionUnit.y, surfaceDirectionUnit.z};
        const auto location =
            world::voronoiSphere::locateDelaunayBarycentricWithHint(*surfaceGrid, direction, hintTriangleIndex);
        double elevationMeters = 0.0;
        double skinKelvin = 0.0;
        glm::vec3 albedo{0.0f};
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const std::uint32_t cellIndex = location.vertexCellIndices[corner];
            const double weight = location.barycentricWeights[corner];
            elevationMeters += weight * relief.cellElevationsMeters[cellIndex];
            skinKelvin += weight * static_cast<double>(relief.cellSurfaceTemperaturesKelvin[cellIndex]);
            albedo += static_cast<float>(weight) * relief.cellMatteAlbedoRgb[cellIndex];
        }

        const bool evaluateSurfaceAlbedo = matteAlbedoRgbOut != nullptr || oceanDecompositionOut != nullptr;
        ImpactCraterOpticalState craterOpticalState{};
        if (relief.hasImpactCraters && relief.impactCatalog && relief.impactSpatialIndex) {
            applyAuthoritativeImpactCraterOverlay(*surfaceGrid, *relief.impactCatalog, *relief.impactSpatialIndex,
                                                  direction, location.nearestCellIndex, elevationMeters,
                                                  evaluateSurfaceAlbedo ? &albedo : nullptr,
                                                  evaluateSurfaceAlbedo ? &craterOpticalState : nullptr, nullptr,
                                                  &location.vertexCellIndices, &location.barycentricWeights);
        }

        OceanAndSeaIceSurfaceDecomposition decomposition{
            .solidBedElevationMeters = elevationMeters,
            .dryBedAlbedoRgb = albedo,
        };
        if (relief.hasAuthoritativeSurfaceWater) {
            applyRawHydrosphereSurfaceOverlay(relief.hydrosphere, location.vertexCellIndices,
                                              location.barycentricWeights, skinKelvin, elevationMeters,
                                              evaluateSurfaceAlbedo ? &albedo : nullptr, &decomposition, nullptr);
        }

        float temperatureFloat = static_cast<float>(skinKelvin);
        if (liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(liveBolideCraters.get())) {
            static_cast<void>(surfaceBolides::applyLiveBolideCraterLedgerOverlay(
                *liveBolideCraters, surfaceDirectionUnit, elevationMeters, temperatureFloat, albedo, true,
                &craterOpticalState));
        }
        if (liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(liveSeismicEdits.get())) {
            static_cast<void>(seismicMechanics::applyLiveSeismicLedgerOverlay(
                *liveSeismicEdits, surfaceDirectionUnit, elevationMeters, temperatureFloat, albedo));
        }
        if (oceanDecompositionOut != nullptr) {
            if (!decomposition.hasWater) {
                decomposition.solidBedElevationMeters = elevationMeters;
            }
            *oceanDecompositionOut = decomposition;
        }
        if (surfaceSkinTemperatureKelvinOut != nullptr) {
            *surfaceSkinTemperatureKelvinOut = static_cast<double>(temperatureFloat);
        }
        if (matteAlbedoRgbOut != nullptr) {
            *matteAlbedoRgbOut = albedo;
        }
        return elevationMeters;
    }
};

struct AuthoritativeSurfaceDatumSample {
    double meanSurfaceRadiusMeters = 0.0;
    double elevationMeters = 0.0;
    double surfaceRadiusMeters = 0.0;
    double skinTemperatureKelvin = 0.0;
    bool usesCrustalSurface = false;
};

[[nodiscard]] inline AuthoritativeSurfaceDatumSample sampleAuthoritativeSurfaceDatum(
    const planetRun::Snapshot& snapshot, const core::Vector3Double& unitDirection, bool includeFullProcessRelief = true,
    const SurfaceRelief* liveSurfaceRelief = nullptr) noexcept {
    AuthoritativeSurfaceDatumSample result{};
    const auto* columns = snapshot.columns();
    if (columns == nullptr || !columns->grid || columns->columnCount() == 0U) {
        return result;
    }
    result.meanSurfaceRadiusMeters = snapshot.reference.meanSurfaceRadiusMeters > 0.0
                                         ? snapshot.reference.meanSurfaceRadiusMeters
                                         : columns->parameters.referenceRadiusMeters;
    std::uint32_t hint = std::numeric_limits<std::uint32_t>::max();
    const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(*columns->grid, unitDirection, hint);
    double elevationMeters = 0.0;
    double skinKelvin = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = location.vertexCellIndices[corner];
        const double weight = location.barycentricWeights[corner];
        elevationMeters += weight * columns->elevationMeters[cellIndex];
        skinKelvin += weight * columns->surfaceTemperatureKelvin[cellIndex];
    }
    OceanAndSeaIceSurfaceDecomposition oceanDecomposition{.solidBedElevationMeters = elevationMeters};
    if (includeFullProcessRelief) {
        if (const auto cachedRelief = acquireAuthoritativeCrustalReliefData(snapshot); cachedRelief) {
            const PlanetarySurfaceRelief& relief = cachedRelief->relief;
            if (relief.hasImpactCraters && relief.impactCatalog && relief.impactSpatialIndex) {
                applyAuthoritativeImpactCraterOverlay(*columns->grid, *relief.impactCatalog, *relief.impactSpatialIndex,
                                                      unitDirection, location.nearestCellIndex, elevationMeters,
                                                      nullptr, nullptr, nullptr, &location.vertexCellIndices,
                                                      &location.barycentricWeights);
            }
            oceanDecomposition.solidBedElevationMeters = elevationMeters;
            if (relief.hasAuthoritativeSurfaceWater) {
                applyRawHydrosphereSurfaceOverlay(relief.hydrosphere, location.vertexCellIndices,
                                                  location.barycentricWeights, skinKelvin, elevationMeters, nullptr,
                                                  &oceanDecomposition, nullptr);
            }
        }
    }
    const bool matchesSnapshot =
        liveSurfaceRelief != nullptr && (liveSurfaceRelief->sourceRunIdentity == 0U ||
                                         (liveSurfaceRelief->sourceRunIdentity == snapshot.runIdentity &&
                                          liveSurfaceRelief->sourceMatterRevision == snapshot.revision()));
    if (matchesSnapshot && liveSurfaceRelief->localFlow &&
        hasValidLocalSurfaceFlowSnapshot(*liveSurfaceRelief->localFlow)) {
        applyLocalSurfaceFlowToAuthoritativeDatum(
            *liveSurfaceRelief->localFlow,
            {unitDirection.coordinateX, unitDirection.coordinateY, unitDirection.coordinateZ}, oceanDecomposition,
            elevationMeters, skinKelvin);
    }
    result.elevationMeters = elevationMeters;
    result.surfaceRadiusMeters = result.meanSurfaceRadiusMeters + elevationMeters;
    result.skinTemperatureKelvin = skinKelvin;
    result.usesCrustalSurface = true;
    return result;
}

} // namespace derivean::engine::surfaceExplorer
