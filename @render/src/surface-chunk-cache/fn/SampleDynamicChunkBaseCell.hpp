#pragma once

#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"
#include "surface-chunk-cache/schema/DynamicFlowCellTemplate.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

inline void sampleDynamicChunkBaseCell(
    const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, glm::dvec2 originMeters,
    double spacingMeters, glm::dvec2 centerCell, bool includeDepositedBolideVoxels, bool elevationOnly,
    std::uint32_t& hintTriangleIndex, const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters,
    const engine::surfaceExplorer::SingleDelaunayTriangleRegion* activeSingleTriangle, bool& hasAnyBlendedCellInOut,
    double& elevationOut, SampledSurfaceCell& cellOut, DynamicFlowCellTemplate& templateOut) noexcept {
    using namespace engine::surfaceExplorer;

    const glm::dvec3 direction =
        computeSurfaceChartDirection(explorer, originMeters + centerCell * spacingMeters, radiusMeters);
    float blendBaseTemperature = 0.0f;
    float blendBaseMoltenBulkTemperature = 0.0f;
    ImpactCraterOpticalState craterOpticalState{};
    OceanAndSeaIceSurfaceDecomposition oceanSurfaceDecomposition{};
    if (planetary != nullptr) {
        const auto sample =
            samplePlanetarySurfaceWithHint(*planetary, direction, hintTriangleIndex, &elevationOut, nullptr,
                                           activeRegionalCraters, elevationOnly, activeSingleTriangle);
        blendBaseTemperature = sample.surfaceTemperatureKelvin;
        blendBaseMoltenBulkTemperature =
            static_cast<float>(resolvePlanetarySampleMoltenBulkTemperatureKelvin(sample, &localFlow));
        craterOpticalState = sample.impactCraterOptical;
        oceanSurfaceDecomposition = sample.oceanSurfaceDecomposition;
        cellOut = SampledSurfaceCell{
            .column = sample.column,
            .surfaceTemperatureKelvin = sample.surfaceTemperatureKelvin,
            .matteAlbedoRgb = sample.matteAlbedoRgb,
            .packedMatteAlbedo = packSurfaceMatteAlbedoToSafeFloat(
                sample.matteAlbedoRgb, computeSurfaceMaterialLiquidWaterFraction(sample),
                computeSurfaceMaterialContinuousWaterMeshFlag(sample), sample.opticalProperties.snowIceCover),
            .stratigraphy = makeStratigraphicWallProfile(sample.stratigraphy),
            .opticalProperties = sample.opticalProperties,
        };
    } else {
        elevationOut = surfaceVoxelColumnElevationMeters(relief.reference);
        cellOut = {relief.reference, 0.0f, defaultMatteSurfaceAlbedoRgb,
                   packSurfaceMatteAlbedoToSafeFloat(defaultMatteSurfaceAlbedoRgb)};
    }
    if (relief.liveBolideCraters &&
        engine::surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get())) {
        float craterTemperatureKelvin = cellOut.surfaceTemperatureKelvin;
        glm::vec3 craterAlbedoRgb = cellOut.matteAlbedoRgb;
        if (engine::surfaceBolides::applyLiveBolideCraterLedgerOverlay(
                *relief.liveBolideCraters, direction, elevationOut, craterTemperatureKelvin, craterAlbedoRgb,
                includeDepositedBolideVoxels, &craterOpticalState)) {
            blendBaseTemperature = craterTemperatureKelvin;
            cellOut.column = makeSurfaceVoxelColumn(elevationOut);
            cellOut.surfaceTemperatureKelvin = craterTemperatureKelvin;
            cellOut.matteAlbedoRgb = craterAlbedoRgb;
            cellOut.packedMatteAlbedo = packSurfaceMatteAlbedoToSafeFloat(craterAlbedoRgb);
            cellOut.stratigraphy = StratigraphicWallProfile{};
            cellOut.opticalProperties =
                sanitizeSurfaceOpticalProperties(SurfaceOpticalProperties{}, craterTemperatureKelvin);
            oceanSurfaceDecomposition = {};
        }
    }
    if (relief.liveSeismicEdits && engine::seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get())) {
        float seismicTemperatureKelvin = cellOut.surfaceTemperatureKelvin;
        glm::vec3 seismicAlbedoRgb = cellOut.matteAlbedoRgb;
        if (engine::seismicMechanics::applyLiveSeismicLedgerOverlay(*relief.liveSeismicEdits, direction, elevationOut,
                                                                    seismicTemperatureKelvin, seismicAlbedoRgb,
                                                                    includeDepositedBolideVoxels)) {
            blendBaseTemperature = seismicTemperatureKelvin;
            cellOut.column = makeSurfaceVoxelColumn(elevationOut);
            cellOut.surfaceTemperatureKelvin = seismicTemperatureKelvin;
            cellOut.matteAlbedoRgb = seismicAlbedoRgb;
            cellOut.packedMatteAlbedo = packSurfaceMatteAlbedoToSafeFloat(seismicAlbedoRgb);
            cellOut.stratigraphy = StratigraphicWallProfile{};
            cellOut.opticalProperties =
                sanitizeSurfaceOpticalProperties(SurfaceOpticalProperties{}, seismicTemperatureKelvin);
            oceanSurfaceDecomposition = {};
        }
    }
    templateOut =
        buildDynamicFlowCellTemplate(localFlow, direction, elevationOut, blendBaseTemperature, cellOut.matteAlbedoRgb,
                                     hasAnyBlendedCellInOut, cellOut.opticalProperties);
    templateOut.baseMoltenBulkTemperatureKelvin = blendBaseMoltenBulkTemperature;
    templateOut.oceanSurfaceDecomposition = oceanSurfaceDecomposition;
}

} // namespace derivean::render::world
