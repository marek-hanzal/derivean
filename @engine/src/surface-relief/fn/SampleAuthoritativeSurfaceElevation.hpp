#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-relief/fn/ApplyAuthoritativeImpactCraterOverlay.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateGeologicalSurfaceOptics.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>
#include <limits>
#include <memory>

namespace derivean::engine::surfaceExplorer {

namespace detail {

[[nodiscard]] inline MultiscaleLandformEvaluation applyCachedAuthoritativeLandformRelief(
    const AuthoritativeCrustalReliefData& cachedRelief, const std::array<std::uint32_t, 3U>& vertexCellIndices,
    const std::array<double, 3U>& barycentricWeights, glm::dvec3 unitDirection, double planetRadiusMeters,
    double surfaceTemperatureKelvin, double& elevationMetersInOut,
    SurfaceProcessPointSample* resolvedProcessSampleOut = nullptr,
    bool* resolvedProcessSampleValidOut = nullptr) noexcept {
    if (!cachedRelief.processFields.valid) {
        return {};
    }
    return applyMultiscaleLandformRelief(
        MultiscaleLandformReliefInputs{
            .processFields = &cachedRelief.processFields,
            .cellPlasticDamages = cachedRelief.cellPlasticDamages,
            .cellLiquidMassFractions = cachedRelief.cellLiquidMassFractions,
            .hydrosphere = &cachedRelief.hydrosphere,
            .hasAuthoritativeSurfaceWater = cachedRelief.hasAuthoritativeSurfaceWater,
            .vertexCellIndices = vertexCellIndices,
            .barycentricWeights = barycentricWeights,
            .surfaceDirectionUnit = unitDirection,
            .planetRadiusMeters = planetRadiusMeters,
            .planetSeed = cachedRelief.planetSeed,
            .surfaceTemperatureKelvin = surfaceTemperatureKelvin,
        },
        elevationMetersInOut, resolvedProcessSampleOut, resolvedProcessSampleValidOut);
}

} // namespace detail

// Zero-drift single-point evaluator reading authoritative Delaunay-interpolated 2D column elevations and temperatures.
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
        if (!extracted || !extracted->surfaceGrid || extracted->surfaceGrid->totalCellCount == 0U) {
            return sampler;
        }
        sampler.snapshot = &planetSnapshot;
        sampler.cachedRelief = extracted;
        sampler.surfaceGrid = extracted->surfaceGrid;
        sampler.meanSurfaceRadiusMeters = extracted->meanSurfaceRadiusMeters;
        sampler.active = true;
        return sampler;
    }

    [[nodiscard]] double sampleElevationMeters(
        glm::dvec3 unitDirection, std::uint32_t& hintTriangleIndex, double* surfaceSkinTemperatureKelvinOut = nullptr,
        glm::vec3* matteAlbedoRgbOut = nullptr,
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

        const core::Vector3Double direction{unitDirection.x, unitDirection.y, unitDirection.z};
        const auto location =
            world::voronoiSphere::locateDelaunayBarycentricWithHint(*surfaceGrid, direction, hintTriangleIndex);
        double elevationMeters = 0.0;
        double skinKelvin = 0.0;
        glm::vec3 albedo{0.0f};
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const std::uint32_t cellIndex = location.vertexCellIndices[corner];
            const double weight = location.barycentricWeights[corner];
            elevationMeters += weight * cachedRelief->cellElevationsMeters[cellIndex];
            skinKelvin += weight * cachedRelief->cellSurfaceTemperaturesKelvin[cellIndex];
            albedo += static_cast<float>(weight) * cachedRelief->cellTopMatteAlbedosRgb[cellIndex];
        }
        const double macroBaseElevationMeters = elevationMeters;
        SurfaceProcessPointSample resolvedProcessSample{};
        bool hasResolvedProcessSample = false;
        const MultiscaleLandformEvaluation landformEvaluation = detail::applyCachedAuthoritativeLandformRelief(
            *cachedRelief, location.vertexCellIndices, location.barycentricWeights, unitDirection,
            meanSurfaceRadiusMeters, skinKelvin, elevationMeters, &resolvedProcessSample, &hasResolvedProcessSample);
        const bool evaluateSurfaceAlbedo = matteAlbedoRgbOut != nullptr || oceanDecompositionOut != nullptr;
        SurfaceOpticalProperties sampledOpticalProperties{};
        if (evaluateSurfaceAlbedo && cachedRelief->processFields.valid) {
            applyGeologicalSurfaceOpticsOverlay(
                cachedRelief->processFields, cachedRelief->cellPlasticDamages, cachedRelief->cellLiquidMassFractions,
                &cachedRelief->hydrosphere, cachedRelief->hasAuthoritativeSurfaceWater, location.vertexCellIndices,
                location.barycentricWeights, unitDirection, meanSurfaceRadiusMeters, cachedRelief->planetSeed,
                elevationMeters, macroBaseElevationMeters, skinKelvin, 0.25, albedo, &sampledOpticalProperties,
                hasResolvedProcessSample ? &resolvedProcessSample : nullptr, landformEvaluation.combinedSlopeMagnitude,
                landformEvaluation.applied ? &landformEvaluation : nullptr);
        }
        if (cachedRelief->hasSolidifiedBasaltCrust) {
            const glm::vec3 preBasaltAlbedo = albedo;
            applySolidifiedBasaltCrustOverlay(
                cachedRelief->cellSolidifiedBasaltCrustWeight, location.vertexCellIndices, location.barycentricWeights,
                unitDirection, meanSurfaceRadiusMeters, cachedRelief->planetSeed, elevationMeters,
                evaluateSurfaceAlbedo ? &albedo : nullptr, 0.25, cachedRelief->cellLiquidMassFractions,
                cachedRelief->cellMeltPercolationThresholds);
            if (evaluateSurfaceAlbedo && sampledOpticalProperties.snowIceCover > 0.0f) {
                albedo = glm::mix(albedo, preBasaltAlbedo, sampledOpticalProperties.snowIceCover);
            }
        }
        ImpactCraterOpticalState craterOpticalState{};
        if (cachedRelief->impactCatalog && cachedRelief->impactSpatialIndex) {
            applyAuthoritativeImpactCraterOverlay(
                *surfaceGrid, *cachedRelief->impactCatalog, *cachedRelief->impactSpatialIndex, direction,
                location.nearestCellIndex, elevationMeters, evaluateSurfaceAlbedo ? &albedo : nullptr,
                evaluateSurfaceAlbedo ? &craterOpticalState : nullptr, nullptr, &location.vertexCellIndices,
                &location.barycentricWeights);
        }
        OceanAndSeaIceSurfaceDecomposition decomposition{
            .solidBedElevationMeters = elevationMeters,
            .dryBedAlbedoRgb = albedo,
        };
        if (cachedRelief->hasAuthoritativeSurfaceWater) {
            applyOceanAndSeaIceSurfaceOverlay(cachedRelief->hydrosphere, location.vertexCellIndices,
                                              location.barycentricWeights, unitDirection, meanSurfaceRadiusMeters,
                                              cachedRelief->planetSeed, skinKelvin, elevationMeters,
                                              evaluateSurfaceAlbedo ? &albedo : nullptr, 0.25,
                                              oceanDecompositionOut != nullptr ? &decomposition : nullptr);
        }

        float temperatureFloat = static_cast<float>(skinKelvin);
        if (liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(liveBolideCraters.get())) {
            static_cast<void>(surfaceBolides::applyLiveBolideCraterLedgerOverlay(*liveBolideCraters, unitDirection,
                                                                                 elevationMeters, temperatureFloat,
                                                                                 albedo, true, &craterOpticalState));
        }
        if (liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(liveSeismicEdits.get())) {
            static_cast<void>(seismicMechanics::applyLiveSeismicLedgerOverlay(
                *liveSeismicEdits, unitDirection, elevationMeters, temperatureFloat, albedo));
        }
        if (oceanDecompositionOut != nullptr) {
            if (!decomposition.hasWater) {
                // Keep decomposition.dryBedAlbedoRgb as the pre-swash un-wetted dry bed albedo recorded before
                // applyOceanAndSeaIceSurfaceOverlay so dynamic Water patch cells never double-darken coastal swash.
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
    const planetRun::Snapshot& snapshot, const core::Vector3Double& unitDirection) noexcept {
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
    if (const auto cachedRelief = acquireAuthoritativeCrustalReliefData(snapshot); cachedRelief) {
        const glm::dvec3 unitDirectionGlm{unitDirection.coordinateX, unitDirection.coordinateY,
                                          unitDirection.coordinateZ};
        static_cast<void>(detail::applyCachedAuthoritativeLandformRelief(
            *cachedRelief, location.vertexCellIndices, location.barycentricWeights, unitDirectionGlm,
            result.meanSurfaceRadiusMeters, skinKelvin, elevationMeters));
        if (cachedRelief->hasSolidifiedBasaltCrust) {
            applySolidifiedBasaltCrustOverlay(
                cachedRelief->cellSolidifiedBasaltCrustWeight, location.vertexCellIndices, location.barycentricWeights,
                unitDirectionGlm, result.meanSurfaceRadiusMeters, cachedRelief->planetSeed, elevationMeters, nullptr,
                0.25, cachedRelief->cellLiquidMassFractions, cachedRelief->cellMeltPercolationThresholds);
        }
        if (cachedRelief->impactCatalog && cachedRelief->impactSpatialIndex) {
            applyAuthoritativeImpactCraterOverlay(*columns->grid, *cachedRelief->impactCatalog,
                                                  *cachedRelief->impactSpatialIndex, unitDirection,
                                                  location.nearestCellIndex, elevationMeters, nullptr, nullptr, nullptr,
                                                  &location.vertexCellIndices, &location.barycentricWeights);
        }
        if (cachedRelief->hasAuthoritativeSurfaceWater) {
            applyOceanAndSeaIceSurfaceOverlay(
                cachedRelief->hydrosphere, location.vertexCellIndices, location.barycentricWeights, unitDirectionGlm,
                result.meanSurfaceRadiusMeters, cachedRelief->planetSeed, skinKelvin, elevationMeters, nullptr, 0.25);
        }
    }
    result.elevationMeters = elevationMeters;
    result.surfaceRadiusMeters = result.meanSurfaceRadiusMeters + elevationMeters;
    result.skinTemperatureKelvin = skinKelvin;
    result.usesCrustalSurface = true;
    return result;
}

} // namespace derivean::engine::surfaceExplorer
