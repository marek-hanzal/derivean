#pragma once

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include "simulation/type/SurfaceDomainLedgerEntry.hpp"
#include "time/type/SimulationClock.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "voxel/type/SurfaceLocalModification.hpp"

#include <array>
#include <cstdint>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::simulation {

// Single kinematic shift recorded for a surface region at a specific committed timeline index.
// planetFallbackState = {depthAnomalyMeters, specificEnthalpyEquivalentKelvin, gpuMaterialIndex, bedrockMeters}.
// Planetary Delaunay spatial patches are reconstructed on demand from deduplicated epoch-keyed vertex
// snapshots on SurfaceRegionPersistenceState rather than copying 6 KB per shift (#107).
struct RecordedSurfaceShift {
    std::uint64_t eventIndex = 0ULL;
    double deltaEastMeters = 0.0;
    double deltaNorthMeters = 0.0;
    glm::vec4 planetFallbackState{0.0f, 2583.3333f, 83.0f, 0.0f};
    double planetFallbackSpecificEnthalpyEquivalentKelvin = 2583.3333333333335; // Full FP64 fallback enthalpy (#86)
    double planetThermalColumnDepthMeters = 0.0;
    engine::voxel::SurfaceAnchor targetAnchor{};
    SurfaceAnchorInteriorColumn targetInteriorColumn{};
    std::uint64_t planetSnapshotEpoch = 0ULL;
    derivean::simulation::material::MaterialIdentifier primaryFluidMaterial =
        derivean::simulation::material::MaterialIdentifier::SilicateMagma;
    std::array<double, engine::gpu::gpuSurfaceDomainCount> postShiftRemainderEastMeters{};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> postShiftRemainderNorthMeters{};
    bool updatesInteriorColumn = false;
    bool hasSpatialPatch = false;
};

// Compact deterministic origin + shift journal retained for every visited region so even after
// hot 50 MB RAM LRU cache eviction, returning to any visited site reconstructs its exact state bit-identically.
struct VisitedSurfaceRegionHistory {
    engine::voxel::SurfaceAnchor currentAnchor{};
    engine::voxel::SurfaceAnchor creationAnchor{};
    std::uint64_t creationEventIndex = 0ULL;
    double creationElapsedTimeSeconds = 0.0;
    double creationAnchorSpecificEnthalpyEquivalentKelvin = 2583.3333333333335;
    double creationThermalColumnDepthMeters = 0.0;
    derivean::simulation::material::MaterialIdentifier creationPrimaryMaterial =
        derivean::simulation::material::MaterialIdentifier::SilicateMagma;
    SurfaceAnchorInteriorColumn creationInteriorColumn{};
    std::uint64_t creationPlanetSnapshotEpoch = 0ULL;
    bool hasCreationSpatialPatch = false;
    std::array<double, engine::gpu::gpuSurfaceDomainCount> creationDomainShiftRemainderEastMeters{};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> creationDomainShiftRemainderNorthMeters{};
    std::vector<RecordedSurfaceShift> appliedShifts;
    std::vector<engine::voxel::SurfaceLocalModification> appliedModifications;
    // Exact cumulative GPU boundary ledger captured upon departing this region (#107),
    // restored at (departureLedgerEventIndex, departureLedgerShiftCount) during evicted Path B replay
    // so shift-history compaction preserves bit-identical boundary accounting as well as cells.
    bool hasDepartureBoundaryLedger = false;
    std::uint64_t departureLedgerEventIndex = 0ULL;
    std::size_t departureLedgerShiftCount = 0U;
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> departureBoundaryLedger{};
    derivean::simulation::time::SimulationClock creationElapsedClock{};
};

} // namespace derivean::render::simulation
