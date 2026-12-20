#pragma once

#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "history/constant/HistoryConstants.hpp"
#include "history/service/PagedHistoryChannel.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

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
    glm::vec3 floorMatteAlbedoRgb{0.052f, 0.049f, 0.046f};
    glm::vec3 ejectaMatteAlbedoRgb{0.105f, 0.098f, 0.090f};
    bool isMetallicIron = false;
    bool isMacroStreamEvent = false;
};

inline constexpr std::uint32_t invalidDepositedVoxelColumnIndex = 0xFFFFFFFFU;
inline constexpr std::int32_t depositedVoxelBlockCellsPerSide = 32;

// Permanent 0.25 m grid-aligned deposited ejecta voxel column committed when a ballistic ejecta cube lands.
struct DepositedBolideVoxelColumn {
    std::int32_t cellX = 0;
    std::int32_t cellY = 0;
    float addedHeightMeters = 0.25f;
    float depositionTemperatureKelvin = 290.0f;
    float ambientTemperatureKelvin = 290.0f;
    double radiativeCoolingRateCoefficient = 0.0;
    ExactBolideTimestamp depositionTimestamp{};
    glm::vec3 matteAlbedoRgb{0.10f, 0.095f, 0.09f};
};

// Planet-fixed tangent chart patch holding permanently landed 0.25 m ejecta columns with O(1) lookup and tight bounds.
struct DepositedBolideVoxelChartPatch {
    std::uint64_t historyEventIdentifier = simulation::history::invalidHistoryEventIdentifier;
    std::uint64_t causeEventIdentifier = simulation::history::invalidHistoryEventIdentifier;
    ExactBolideTimestamp sourceImpactTimestamp{};
    glm::dvec3 chartUpUnit{0.0, 1.0, 0.0};
    glm::dvec3 chartEastUnit{1.0, 0.0, 0.0};
    glm::dvec3 chartSouthUnit{0.0, 0.0, 1.0};
    double planetRadiusMeters = 6.371e6;
    std::int32_t minimumCellX = 0;
    std::int32_t maximumCellX = 0;
    std::int32_t minimumCellY = 0;
    std::int32_t maximumCellY = 0;
    core::Vector3Double boundingCenterDirection{0.0, 1.0, 0.0};
    double minimumNormalDot = 1.0;
    double boundingRadiusMeters = 0.0;
    float maximumAddedHeightMeters = 0.0f;
    std::vector<DepositedBolideVoxelColumn> columns;
    std::vector<std::uint32_t> cellHashSlots;
    std::vector<std::uint64_t> occupiedBlockKeys;
    bool isMacroStreamEvent = false;
};

using BolideCraterHistoryChannel =
    simulation::history::PagedHistoryChannel<PersistentBolideCraterEdit, bolideCraterHistoryRecordsPerPage>;
using DepositedBolideVoxelPatchHistoryChannel =
    simulation::history::PagedHistoryChannel<DepositedBolideVoxelChartPatch, bolideDepositedPatchHistoryRecordsPerPage>;

// Immutable copy-on-write ledger of permanent Day-Time bolide excavations and landed 0.25 m ejecta columns.
struct LiveBolideCraterLedger {
    std::uint64_t ledgerRevision = 0U;
    std::uint64_t thermalBucketRevision = 0U;
    ExactBolideTimestamp currentTimestamp{};
    BolideCraterHistoryChannel craters{};
    DepositedBolideVoxelPatchHistoryChannel depositedVoxelPatches{};
};

} // namespace derivean::engine::surfaceBolides
