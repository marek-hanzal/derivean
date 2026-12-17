// Cohesive zero-drift single-point authoritative elevation, datum, skin temperature, and EOS albedo sampler (405
// lines).
#pragma once

#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "regional-crust-cascade/fn/EvaluateRegionalCrustCascade.hpp"
#include "regional-crust-cascade/fn/ReadSurfaceCapMeltingWindow.hpp"
#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/service/RegionalCrustCascadeCache.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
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
    std::shared_ptr<const AuthoritativeCrustalReliefData> cachedRelief;
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> surfaceGrid;
    std::shared_ptr<const simulation::sphericalMultigrid::MantleToSurfaceGridMapping> mantleMapping;
    std::shared_ptr<const simulation::crustalImpacts::ImpactCraterSpatialIndex> impactSpatialIndex;
    std::shared_ptr<const surfaceBolides::LiveBolideCraterLedger> liveBolideCraters;
    std::shared_ptr<const seismicMechanics::LiveSeismicLedger> liveSeismicEdits;
    mutable std::shared_ptr<regionalCrustCascade::RegionalCrustCascadeCache> regionalCascadeCache;
    simulation::crustalSurface::SpeciesPropertyLookup speciesLookup{};
    SpeciesOpticalLookup opticalLookup{};
    double meanSurfaceRadiusMeters = 0.0;
    double characteristicCellSpacingMeters = 0.0;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    bool hasPlasticDamage = false;
    bool isUniformElevation = true;
    bool hasAnyPotentialCascadeMobileFluid = false;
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

        if (const auto acquiredRelief = acquireAuthoritativeCrustalReliefData(planetSnapshot);
            acquiredRelief && acquiredRelief->usesCrustalSurfaceGrid &&
            acquiredRelief->surfaceGrid == sampler.surfaceGrid) {
            sampler.cachedRelief = acquiredRelief;
            sampler.impactSpatialIndex = acquiredRelief->impactSpatialIndex;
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
        for (std::uint32_t cellIndex = 0U; cellIndex < crustal->cellCount; ++cellIndex) {
            const float heatFlux = cellIndex < crustal->surfaceFluidHeatFluxWattsPerSquareMeter.size()
                                       ? crustal->surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex]
                                       : 0.0f;
            const float fluidThickness = cellIndex < crustal->emplacedSurfaceFluidThicknessMeters.size()
                                             ? crustal->emplacedSurfaceFluidThicknessMeters[cellIndex]
                                             : 0.0f;
            const float skinKelvin = cellIndex < crustal->surfaceSkinTemperatureKelvin.size()
                                         ? crustal->surfaceSkinTemperatureKelvin[cellIndex]
                                         : 0.0f;
            if ((std::isfinite(heatFlux) && heatFlux > 0.0f) ||
                (std::isfinite(fluidThickness) && fluidThickness > 0.01f && std::isfinite(skinKelvin) &&
                 skinKelvin >= 900.0f)) {
                sampler.hasAnyPotentialCascadeMobileFluid = true;
                break;
            }
        }
        if (!sampler.isUniformElevation) {
            sampler.regionalCascadeCache = std::make_shared<regionalCrustCascade::RegionalCrustCascadeCache>();
        }
        sampler.active = true;
        return sampler;
    }

    struct CascadeMoltenFluidSample {
        double mobileDepthMeters = 0.0;
        double solidusTemperatureKelvin = 0.0;
        double liquidusTemperatureKelvin = 0.0;
    };

    [[nodiscard]] double sampleElevationMeters(
        glm::dvec3 unitDirection, std::uint32_t& triangleHintInOut, double* surfaceSkinTemperatureKelvinOut = nullptr,
        glm::vec3* matteAlbedoRgbOut = nullptr,
        CascadeMoltenFluidSample* cascadeMoltenFluidOut = nullptr) const noexcept {
        if (cascadeMoltenFluidOut != nullptr) {
            *cascadeMoltenFluidOut = {};
        }
        if (!active) {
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
            world::voronoiSphere::locateDelaunayBarycentricWithHint(*surfaceGrid, direction, triangleHintInOut);

        struct TriangleVertexSamples {
            std::array<double, 3U> elevations{};
            std::array<double, 3U> damages{};
            std::array<double, 3U> horizons{};
            std::array<double, 3U> slopes{};
            std::array<CellStratigraphySummary, 3U> stratigraphy{};
            float surfaceTemperatureKelvin = 0.0f;
            glm::vec3 fallbackAlbedo{};
        };

        const auto loadTriangleVertices = [&]() noexcept -> TriangleVertexSamples {
            TriangleVertexSamples vertices{};
            const std::size_t cellCount = surfaceGrid->totalCellCount;
            const bool useCachedArrays = cachedRelief != nullptr &&
                                         cachedRelief->cellElevationsMeters.size() == cellCount &&
                                         cachedRelief->cellHorizonElevationsMeters.size() == cellCount &&
                                         cachedRelief->cellPlasticDamages.size() == cellCount &&
                                         cachedRelief->cellSlopeMagnitudes.size() == cellCount &&
                                         cachedRelief->cellSurfaceTemperaturesKelvin.size() == cellCount &&
                                         cachedRelief->cellStratigraphy.size() == cellCount &&
                                         cachedRelief->cellTopMatteAlbedosRgb.size() == cellCount;
            double interpolatedTemperature = 0.0;
            glm::vec3 interpolatedAlbedo{0.0f, 0.0f, 0.0f};
            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                const std::uint32_t cellIndex = location.vertexCellIndices[corner];
                const double weight = location.barycentricWeights[corner];
                const auto summary =
                    useCachedArrays
                        ? SingleCrustalCellReliefSummary{
                              .elevationMeters = cachedRelief->cellElevationsMeters[cellIndex],
                              .horizonElevationMeters = cachedRelief->cellHorizonElevationsMeters[cellIndex],
                              .skinTemperatureKelvin = cachedRelief->cellSurfaceTemperaturesKelvin[cellIndex],
                              .plasticDamage = cachedRelief->cellPlasticDamages[cellIndex],
                              .slopeMagnitude = cachedRelief->cellSlopeMagnitudes[cellIndex],
                              .stratigraphy = cachedRelief->cellStratigraphy[cellIndex],
                              .topMatteAlbedoRgb = cachedRelief->cellTopMatteAlbedosRgb[cellIndex],
                          }
                        : extractSingleCrustalCellReliefSummary(*crustalSurface, *surfaceGrid, speciesLookup,
                                                                opticalLookup, meanSurfaceRadiusMeters, cellIndex);
                vertices.elevations[corner] = summary.elevationMeters;
                vertices.damages[corner] = static_cast<double>(summary.plasticDamage);
                vertices.horizons[corner] = summary.horizonElevationMeters;
                vertices.slopes[corner] = static_cast<double>(summary.slopeMagnitude);
                vertices.stratigraphy[corner] = summary.stratigraphy;
                interpolatedTemperature +=
                    weight * static_cast<double>(static_cast<float>(summary.skinTemperatureKelvin));
                interpolatedAlbedo += static_cast<float>(weight) * summary.topMatteAlbedoRgb;
            }
            vertices.surfaceTemperatureKelvin = static_cast<float>(interpolatedTemperature);
            vertices.fallbackAlbedo = interpolatedAlbedo;
            return vertices;
        };

        const auto applyLiveBolideEdits = [&](double elevationMeters, double& skinKelvinInOut,
                                              glm::vec3& albedoInOut) noexcept -> double {
            float skinKelvinFloat = static_cast<float>(skinKelvinInOut);
            bool modified = false;
            if (liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(liveBolideCraters.get())) {
                modified |= surfaceBolides::applyLiveBolideCraterLedgerOverlay(
                    *liveBolideCraters, unitDirection, elevationMeters, skinKelvinFloat, albedoInOut);
            }
            if (liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(liveSeismicEdits.get())) {
                modified |= seismicMechanics::applyLiveSeismicLedgerOverlay(
                    *liveSeismicEdits, unitDirection, elevationMeters, skinKelvinFloat, albedoInOut);
            }
            if (modified) {
                skinKelvinInOut = static_cast<double>(skinKelvinFloat);
            }
            return elevationMeters;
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
                regionalCrustCascade::RegionalCrustTileStage::StageCOutcrop);
            if (cascadeSample.valid && !cascadeSample.isTriviallyFlat) {
                const auto populateCascadeMoltenFluid = [&](double effectiveSkinKelvin) noexcept {
                    // Couple live SurfaceFlow strictly to genuine liquid mobile fluid present in the regional cascade
                    // (mobileFluidThicknessMeters > 1 mm at T_skin >= surface-cap solidus), never synthesizing fluid
                    // from solidified crustal deposits and remaining a strict no-op on cold or solidified rock.
                    if (cascadeMoltenFluidOut == nullptr || !(cascadeSample.mobileFluidThicknessMeters > 1.0e-3f)) {
                        return;
                    }
                    const auto meltingWindow = regionalCrustCascade::readSurfaceCapMeltingWindowKelvin(
                        crustalSurface, speciesLookup, location.nearestCellIndex);
                    if (effectiveSkinKelvin >= meltingWindow.solidusKelvin &&
                        meltingWindow.liquidusKelvin > meltingWindow.solidusKelvin) {
                        cascadeMoltenFluidOut->mobileDepthMeters =
                            static_cast<double>(cascadeSample.mobileFluidThicknessMeters);
                        cascadeMoltenFluidOut->solidusTemperatureKelvin = meltingWindow.solidusKelvin;
                        cascadeMoltenFluidOut->liquidusTemperatureKelvin = meltingWindow.liquidusKelvin;
                    }
                };
                if (matteAlbedoRgbOut == nullptr) {
                    double effectiveSkinKelvin = 0.0;
                    if (surfaceSkinTemperatureKelvinOut != nullptr || cascadeMoltenFluidOut != nullptr) {
                        double skinKelvin = 0.0;
                        for (std::size_t corner = 0U; corner < 3U; ++corner) {
                            const std::uint32_t cellIndex = location.vertexCellIndices[corner];
                            const float rawSkin = cellIndex < crustalSurface->surfaceSkinTemperatureKelvin.size()
                                                      ? crustalSurface->surfaceSkinTemperatureKelvin[cellIndex]
                                                      : 0.0f;
                            skinKelvin +=
                                location.barycentricWeights[corner] *
                                ((std::isfinite(rawSkin) && rawSkin > 0.0f) ? static_cast<double>(rawSkin) : 0.0);
                        }
                        effectiveSkinKelvin =
                            std::max(skinKelvin, static_cast<double>(cascadeSample.radiantTemperatureOverrideKelvin));
                    }
                    glm::vec3 scratchAlbedo = defaultMatteSurfaceAlbedoRgb;
                    const double finalElevationMeters =
                        applyLiveBolideEdits(cascadeSample.elevationMeters, effectiveSkinKelvin, scratchAlbedo);
                    if (surfaceSkinTemperatureKelvinOut != nullptr) {
                        *surfaceSkinTemperatureKelvinOut = effectiveSkinKelvin;
                    }
                    populateCascadeMoltenFluid(effectiveSkinKelvin);
                    return finalElevationMeters;
                }
                const TriangleVertexSamples vertices = loadTriangleVertices();
                const double linearBaseElevation = location.barycentricWeights[0] * vertices.elevations[0] +
                                                   location.barycentricWeights[1] * vertices.elevations[1] +
                                                   location.barycentricWeights[2] * vertices.elevations[2];
                const auto evaluated = evaluateUnifiedCrustalSurfacePointFromCascade(
                    cascadeSample, linearBaseElevation, vertices.horizons, vertices.stratigraphy,
                    location.barycentricWeights, true, vertices.surfaceTemperatureKelvin, vertices.fallbackAlbedo);
                double effectiveSkinKelvin = static_cast<double>(evaluated.effectiveTemperatureKelvin);
                glm::vec3 effectiveAlbedo = evaluated.matteAlbedoRgb;
                const double finalElevationMeters =
                    applyLiveBolideEdits(evaluated.elevationMeters, effectiveSkinKelvin, effectiveAlbedo);
                if (surfaceSkinTemperatureKelvinOut != nullptr) {
                    *surfaceSkinTemperatureKelvinOut = effectiveSkinKelvin;
                }
                populateCascadeMoltenFluid(effectiveSkinKelvin);
                *matteAlbedoRgbOut = effectiveAlbedo;
                return finalElevationMeters;
            }
        }

        const TriangleVertexSamples vertices = loadTriangleVertices();
        const auto evaluated = evaluateUnifiedCrustalSurfacePoint(
            *surfaceGrid, direction, location.nearestCellIndex, vertices.elevations, vertices.damages,
            vertices.horizons, vertices.slopes, vertices.stratigraphy, location.barycentricWeights,
            characteristicCellSpacingMeters, hasPlasticDamage, true, vertices.surfaceTemperatureKelvin,
            vertices.fallbackAlbedo, impactSpatialIndex ? &crustalSurface->impactCatalog : nullptr,
            impactSpatialIndex.get());
        double effectiveSkinKelvin = static_cast<double>(evaluated.effectiveTemperatureKelvin);
        glm::vec3 effectiveAlbedo = evaluated.matteAlbedoRgb;
        const double finalElevationMeters =
            applyLiveBolideEdits(evaluated.elevationMeters, effectiveSkinKelvin, effectiveAlbedo);
        if (surfaceSkinTemperatureKelvinOut != nullptr) {
            *surfaceSkinTemperatureKelvinOut = effectiveSkinKelvin;
        }
        if (matteAlbedoRgbOut != nullptr) {
            *matteAlbedoRgbOut = effectiveAlbedo;
        }
        return finalElevationMeters;
    }
};

// Single authoritative elevation, radial distance (R = meanSurfaceRadiusMeters + elevationMeters), and radiating skin
// temperature datum shared identically across MCP queries, 2D planetary maps, and 3D surface relief.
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
    if (!snapshot.sample || !snapshot.sample->matter || !snapshot.sample->matter->grid ||
        !snapshot.sample->matter->fields) {
        return result;
    }
    const auto& matter = *snapshot.sample->matter;
    result.meanSurfaceRadiusMeters = matter.reference.meanSurfaceRadiusMeters;
    result.surfaceRadiusMeters = result.meanSurfaceRadiusMeters;

    const auto extracted = acquireAuthoritativeCrustalReliefData(snapshot);
    if (extracted && extracted->usesCrustalSurfaceGrid && extracted->surfaceGrid &&
        extracted->cellElevationsMeters.size() == extracted->surfaceGrid->totalCellCount) {
        std::uint32_t hint = std::numeric_limits<std::uint32_t>::max();
        const auto location =
            world::voronoiSphere::locateDelaunayBarycentricWithHint(*extracted->surfaceGrid, unitDirection, hint);
        double elevationMeters = 0.0;
        double skinKelvin = 0.0;
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const std::uint32_t cellIndex = location.vertexCellIndices[corner];
            const double weight = location.barycentricWeights[corner];
            elevationMeters += weight * extracted->cellElevationsMeters[cellIndex];
            if (cellIndex < extracted->cellSurfaceTemperaturesKelvin.size()) {
                skinKelvin += weight * extracted->cellSurfaceTemperaturesKelvin[cellIndex];
            }
        }
        if (extracted->impactCatalog != nullptr && extracted->impactSpatialIndex != nullptr &&
            extracted->impactSpatialIndex->hasAnyActiveCraters && !extracted->impactCatalog->macroCraters.empty()) {
            const auto impactSample = simulation::crustalImpacts::evaluateMacroImpactCratersAtDirection(
                *extracted->impactCatalog, *extracted->impactSpatialIndex, unitDirection, location.nearestCellIndex,
                25'000.0);
            elevationMeters += impactSample.elevationDeltaMeters;
        }
        result.elevationMeters = elevationMeters;
        result.surfaceRadiusMeters = result.meanSurfaceRadiusMeters + elevationMeters;
        result.skinTemperatureKelvin = skinKelvin;
        result.usesCrustalSurface = true;
        return result;
    }

    const std::uint32_t columnIndex = world::voronoiSphere::locateVoronoiCell(*matter.grid, unitDirection);
    if (columnIndex < matter.fields->surfaceRadiusMeters.size()) {
        result.elevationMeters = matter.fields->surfaceRadiusMeters[columnIndex] - result.meanSurfaceRadiusMeters;
        result.surfaceRadiusMeters = result.meanSurfaceRadiusMeters + result.elevationMeters;
        result.skinTemperatureKelvin = snapshot.surfaceSkinTemperatureKelvin(columnIndex);
    }
    return result;
}

} // namespace derivean::engine::surfaceExplorer
