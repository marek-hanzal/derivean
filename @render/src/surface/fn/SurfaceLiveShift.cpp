#include "surface/fn/SurfaceLiveShift.hpp"

#include "gpu/fn/BuildGpuSurfaceDomains.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "planet/fn/ReadPlanetState.hpp"
#include "surface/fn/DispatchSurfaceShift.hpp"
#include "surface/modification/fn/SurfaceLocalModificationPersistence.hpp"
#include "thermal/fn/SampleSurfaceInteriorColumn.hpp"
#include "replay/fn/ResolvePlanetSnapshotEpoch.hpp"
#include "replay/fn/RecordSurfaceRegionShift.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>

namespace derivean::render::simulation {

void recordPendingLiveSurfaceShift(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) {
    const double eastwardShiftMeters = worldState.pendingGpuShiftEastMeters;
    const double northwardShiftMeters = worldState.pendingGpuShiftNorthMeters;
    const auto& anchor = worldState.surfaceAnchor;
    const bool changesHostingPlanetCell = anchor.hostingPlanetCellIndex !=
        persistence.activeRegionHistory.currentAnchor.hostingPlanetCellIndex;

    // Sample fresh planetary terrain for new outer columns and fresh interior state when changing hosts.
    constexpr std::size_t outermostDomainIndex = engine::gpu::gpuSurfaceDomainCount - 1U;
    const double outermostSpacingMeters = engine::gpu::gpuSurfaceDomainSpacingMeters[outermostDomainIndex];
    const bool willExposeOutermostColumn =
        std::abs(resources.domainShiftRemainderEastMeters[outermostDomainIndex] + eastwardShiftMeters) >=
            0.5 * outermostSpacingMeters ||
        std::abs(resources.domainShiftRemainderNorthMeters[outermostDomainIndex] + northwardShiftMeters) >=
            0.5 * outermostSpacingMeters;
    if ((willExposeOutermostColumn || changesHostingPlanetCell) &&
        !hasCurrentPlanetSnapshot(resources, worldState, commandBuffer) &&
        !syncCurrentPlanetStateBlocking(resources, worldState, commandBuffer)) {
        std::fprintf(stderr, "[render] Live surface shift is waiting for a usable planetary snapshot.\n");
        return;
    }

    const std::uint64_t planetSnapshotEpoch = resolveCurrentPlanetSnapshotEpoch(persistence, worldState);
    const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        anchor.anchorDirection
    );
    const auto spatialPatch = engine::gpu::sampleSurfacePlanetSpatialPatchAndCaptureVertices(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        anchor,
        planetSnapshotEpoch,
        persistence.recordedPlanetCellSnapshots
    );
    const glm::vec4 fallbackState{
        0.0f,
        static_cast<float>(anchorSample.specificEnthalpyEquivalentKelvin),
        static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(
            derivean::simulation::material::resolveThermodynamicMaterialIdentifier(
                worldState.currentPlanetState.primaryFluidMaterial
            )
        )),
        static_cast<float>(anchorSample.bedrockElevationMeters),
    };
    SurfaceAnchorInteriorColumn hostInteriorColumn{};
    if (changesHostingPlanetCell) {
        hostInteriorColumn = sampleAuthoritativeHostInteriorColumn(worldState, anchor);
    }
    if (!preparePersistentModifiedSitesForAnchor(resources, persistence, worldState, anchor)) {
        std::fprintf(stderr, "[render] Failed to evolve overlapping persistent modified site before live surface shift.\n");
    }
    const auto crustRelief = engine::gpu::buildSurfaceCrustReliefParams(worldState.planetConfiguration, anchor);
    const auto& configuration = worldState.planetConfiguration;
    const double fallbackFloorTemperatureKelvin = configuration.enableRadiativeCoolingToSpace
        ? std::min(configuration.minimumTemperatureKelvin, configuration.spaceBackgroundTemperatureKelvin)
        : configuration.minimumTemperatureKelvin;
    if (!dispatchSurfaceShift(
            commandBuffer,
            resources,
            eastwardShiftMeters,
            northwardShiftMeters,
            fallbackState,
            anchorSample.specificEnthalpyEquivalentKelvin,
            anchorSample.fluidDepthMeters,
            &spatialPatch,
            &crustRelief,
            changesHostingPlanetCell ? &hostInteriorColumn : nullptr,
            fallbackFloorTemperatureKelvin
        )) {
        std::fprintf(stderr, "[render] Live GPU surface shift or interior column upload failed; preserving pending shift for retry.\n");
        return;
    }

    if (!compositePersistentModifiedSitesOnCommandBuffer(commandBuffer, resources, persistence, worldState, anchor, false)) {
        std::fprintf(stderr, "[render] Persistent modified site composite failed after live surface shift; site remains pending.\n");
    }
    worldState.pendingGpuShiftEastMeters = 0.0;
    worldState.pendingGpuShiftNorthMeters = 0.0;
    recordActiveRegionShift(
        persistence,
        anchor,
        eastwardShiftMeters,
        northwardShiftMeters,
        fallbackState,
        anchorSample.specificEnthalpyEquivalentKelvin,
        anchorSample.fluidDepthMeters,
        hostInteriorColumn,
        changesHostingPlanetCell,
        planetSnapshotEpoch,
        worldState.currentPlanetState.primaryFluidMaterial,
        spatialPatch.hasSpatialSamples,
        resources.domainShiftRemainderEastMeters,
        resources.domainShiftRemainderNorthMeters
    );
}

} // namespace derivean::render::simulation
