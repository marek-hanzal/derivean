#pragma once

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "gpu/type/SurfacePlanetSpatialPatch.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "simulation/type/CommittedSimulationEventLedger.hpp"
#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include "simulation/type/SurfaceDomainLedgerEntry.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "voxel/type/SurfaceLocalModification.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render::simulation {

// Authoritative physical-location record for a modified surface region anchored to a canonical
// geographic frame on the planet sphere (#113). Evolves strictly on the GPU across committed
// simulation events (including orbital macro-warps) and composites idempotently onto any visiting anchor.
struct PersistentModifiedSurfaceSite {
    static constexpr std::uint8_t kDomainAbsent = 0U;
    static constexpr std::uint8_t kDomainPartiallyMaterialized = 1U;
    static constexpr std::uint8_t kDomainFullyMaterialized = 2U;

    engine::voxel::SurfaceAnchor canonicalAnchor{};
    std::uint64_t creationEventIndex = 0ULL;
    double creationElapsedTimeSeconds = 0.0;
    double creationAnchorSpecificEnthalpyEquivalentKelvin = 2583.3333333333335;
    double creationThermalColumnDepthMeters = 0.0;
    derivean::simulation::material::MaterialIdentifier creationPrimaryMaterial =
        derivean::simulation::material::MaterialIdentifier::SilicateMagma;
    SurfaceAnchorInteriorColumn creationInteriorColumn{};
    std::uint64_t creationPlanetSnapshotEpoch = 0ULL;
    bool hasCreationSpatialPatch = false;
    engine::gpu::SurfacePlanetSpatialPatch creationSpatialPatch{};
    double influenceRadiusMeters = 0.0;
    bool hasMobileFluidDisturbance = false;
    std::uint64_t latestModificationIdentifier = 0ULL;
    std::vector<engine::voxel::SurfaceLocalModification> modifications;

    // Pre-warp live/radiative events and orbital macro-warp radiative cooling steps archived before
    // committedSimulationEvents resets on orbitalMacroEpoch advance (#113, #137).
    CommittedSimulationEventLedger archivedPreWarpEvents{};
    CommittedSimulationEventLedger pendingOrbitalWarpEvents{};
    std::uint64_t evolvedArchivedEventCursor = 0ULL;

    bool hasEvolvedSnapshot = false;
    std::uint64_t evolvedEventIndex = 0ULL;
    std::size_t evolvedModificationCount = 0U;
    std::uint64_t lastUsedSequenceNumber = 0ULL;
    std::vector<engine::gpu::GpuSurfaceCellState> evolvedSurfaceCellStates;
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> evolvedBoundaryLedger{};
    SurfaceAnchorInteriorColumn evolvedInteriorColumn{};

    std::array<std::uint8_t, engine::gpu::gpuSurfaceDomainCount> domainMaterializationState{0U, 0U, 0U, 0U};
    std::array<std::size_t, engine::gpu::gpuSurfaceDomainCount> materializedModificationCountPerDomain{0U, 0U, 0U, 0U};
};

} // namespace derivean::render::simulation
