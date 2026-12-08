#pragma once

#include "replay/type/RecordedSurfaceShift.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "thermal/type/SurfaceAnchorInteriorColumn.hpp"
#include "surface/ledger/type/SurfaceDomainLedgerEntry.hpp"
#include "time/type/SimulationClock.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "voxel/type/SurfaceLocalModification.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::render::simulation {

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
