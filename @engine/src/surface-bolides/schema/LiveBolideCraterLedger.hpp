#pragma once

#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "deposited-voxel-grid/schema/DepositedVoxelChartPatch.hpp"
#include "history/constant/HistoryConstants.hpp"
#include "history/service/PagedHistoryChannel.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"

#include <cstdint>

namespace derivean::engine::surfaceBolides {

// Permanent physical Day-Time crater excavation record applied directly to SurfaceRelief,
// UnifiedAuthoritativeElevationSampler, SurfaceChunkGeometryCache, and Jolt collision tiles.
struct PersistentBolideCraterEdit {
    std::uint64_t eventIdentifier = 0U;
    std::uint64_t historyEventIdentifier = simulation::history::invalidHistoryEventIdentifier;
    std::uint64_t causeEventIdentifier = simulation::history::invalidHistoryEventIdentifier;
    ExactBolideTimestamp impactTimestamp{};
    simulation::crustalImpacts::ImpactCraterRecord crater{};
    simulation::crustalImpacts::PreparedObliqueCraterGeometry preparedGeometry{};
    double planetRadiusMeters = 6.371e6;
    double surfaceGravityMetersPerSecondSquared = 9.81;
    double outerBoundingRadiusMeters = 0.0;
    double minimumNormalDot = -1.0;
    double peakShockFloorTemperatureKelvin = 1900.0;
    double ambientFloorTemperatureKelvin = 290.0;
    double radiativeCoolingRateCoefficient = 2.0e-12;
    double impactMeltVolumeCubicMeters = 0.0;
    double shockThermalEnergyJoules = 0.0;
    double analyticalEjectaVolumeScale = 1.0;
    double excavationDurationSeconds = 0.0;
    int lastCommittedExcavationStep = 6;
    bool isMetallicIron = false;
    bool isMacroStreamEvent = false;
};

} // namespace derivean::engine::surfaceBolides

namespace derivean::simulation::history {
namespace detail {
extern template class PagedHistoryPageDirectory<engine::surfaceBolides::PersistentBolideCraterEdit,
                                                engine::surfaceBolides::bolideCraterHistoryRecordsPerPage>;
} // namespace detail
extern template class PagedHistoryChannel<engine::surfaceBolides::PersistentBolideCraterEdit,
                                          engine::surfaceBolides::bolideCraterHistoryRecordsPerPage>;
} // namespace derivean::simulation::history

namespace derivean::engine::surfaceBolides {

using depositedVoxelGrid::depositedVoxelBlockCellsPerSide;
using depositedVoxelGrid::invalidDepositedVoxelColumnIndex;
using DepositedBolideVoxelColumn = depositedVoxelGrid::DepositedVoxelColumn;
using DepositedBolideVoxelChartPatch = depositedVoxelGrid::DepositedVoxelChartPatch;
using DepositedBolideVoxelPatchHistoryChannel = depositedVoxelGrid::DepositedVoxelPatchHistoryChannel;

using BolideCraterHistoryChannel =
    simulation::history::PagedHistoryChannel<PersistentBolideCraterEdit, bolideCraterHistoryRecordsPerPage>;

// Immutable copy-on-write ledger of permanent Day-Time bolide excavations and landed 0.25 m ejecta columns.
struct LiveBolideCraterLedger {
    std::uint64_t ledgerRevision = 0U;
    std::uint64_t thermalBucketRevision = 0U;
    ExactBolideTimestamp currentTimestamp{};
    BolideCraterHistoryChannel craters{};
    DepositedBolideVoxelPatchHistoryChannel depositedVoxelPatches{};
};

} // namespace derivean::engine::surfaceBolides
