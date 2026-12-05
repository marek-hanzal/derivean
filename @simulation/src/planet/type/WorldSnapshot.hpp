#pragma once

#include "astronomy/fn/Tide.hpp"
#include "geometry/type/Vec3.hpp"
#include "glaciology/type/IceState.hpp"
#include "grid/type/PlanetaryGrids.hpp"
#include "hydrology/type/HydrologyState.hpp"
#include "planet/type/GeologyStatus.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/GeologicalMemory.hpp"
#include "tectonics/type/StructuralFabric.hpp"
#include "tectonics/type/SurfaceExchange.hpp"
#include "terrain/type/StructuralContract.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::planet {

// Opaque spatial-coherence hint passed by external modules (`@engine`, `@app`) into semantic
// `@simulation` queries without exposing underlying mesh topology or cell indexing.
struct QueryHint {
    int32_t token{-1};
};

// Distinguishes instantaneous snapshots ([committed, committed]) from interval-mean snapshots
// ([previousGeologyTimeYears, committed], the interval over which ProcessMemoryBlock fluxes &
// exchange were integrated during the latest committed geological step).
enum class FieldValidityKind : uint8_t {
    Instantaneous = 0,
    IntervalMean = 1,
};

// Explicit temporal-validity status for historical/out-of-interval regional patch queries.
enum class SnapshotTemporalStatus : uint8_t {
    Valid = 0,
    OutOfValidityInterval = 1, // requestedTimeYears < validity.startYears (historical epoch not retained)
};

struct FieldValidityInterval {
    double startYears{};
    double endYears{};
    FieldValidityKind kind{FieldValidityKind::Instantaneous};
};

// Authoritative provenance and temporal-coherence metadata stamped on every published snapshot/patch.
struct SnapshotMetadata {
    double requestedTimeYears{};
    double committedGeologyTimeYears{};
    double atmosphericStateTimeSeconds{};
    FieldValidityInterval validity{};
    SnapshotTemporalStatus temporalStatus{SnapshotTemporalStatus::Valid};
    uint64_t snapshotRevision{};
    uint32_t physicsModelVersion{};
    grid::PlanetaryGridSpec gridSpec{};
};

// Semantic planetary telemetry and scalar summary (Voronoi-area-weighted landFraction, no raw mesh leaks).
struct PlanetSummary {
    uint64_t seed{};
    grid::PlanetaryGridSpec gridSpec{};
    double ageYears{};
    double pendingYears{};
    double surfaceKelvin{};
    double co2Bar{};
    double landFraction{}; // Voronoi-area-weighted dry land fraction in [0, 1]
    double lithosphereKm{};
    double seaLevel{};
    double salinity{};
    double marineBio{};
    double weatherDatumM{};
    double primitiveSilicaMassFraction{0.45};
    double magneticFieldMicroT{};
    int magneticPolarity{1};
    double reversalFactor{};
    bool snowballActive{};
    bool hasOcean{};
    bool magmaOceanClosed{};
    bool nucleated{};
    bool hasVolcanicDeposits{};
    astronomy::WetTideMoments tideMoments{};
    const char* stageLabel{""};
    size_t eventCount{};
    GeologyStepStatus lastGeologyStatus{};
};

// Macro-scale elevation & climate sample returned by encapsulated planet queries.
struct PlanetMacroClimate {
    double elevationM{};
    double temperatureK{};
};

// Compact per-cell stratigraphic stack copied into Category 1 immutable material memory.
struct CellStratigraphy {
    std::array<tectonics::StratigraphicUnit, tectonics::MaxStratigraphicUnits> units{};
    uint8_t count{};
    float erodedTopM{};
    uint32_t truncatedUnitId{};
    float truncatedAgeYears{-1.0f};
};

// Category 1 (Persistent Material Memory): immutable shared block of stratigraphic columns and crustal lithology.
struct MaterialMemoryBlock {
    uint64_t revision{};
    double primitiveSilicaMassFraction{0.45};
    std::vector<CellStratigraphy> stratigraphy;
    tectonics::CrustState crust;
};

// Category 2 (Persistent Structural Memory): immutable shared block of multi-family fabric and advected faults.
struct StructuralMemoryBlock {
    uint64_t revision{};
    tectonics::StructuralFabric fabric;
};

// Category 3 (Short-Term Process Memory): immutable shared block of active climate, topography, and runoff fluxes.
struct ProcessMemoryBlock {
    uint64_t revision{};
    double seaLevelM{};
    double surfaceKelvin{};
    double co2Bar{};
    std::vector<float> elevationM;
    std::vector<float> temperatureK;
    std::vector<float> precipitation;
    std::vector<float> riverDischargeM3Yr;
    std::vector<double> mouthDischargeM3Yr;
    std::vector<hydrology::SedimentClassBudget> sedimentBudgetM3;
    std::vector<tectonics::SurfaceExchange> landformExchange;
    glaciology::IceState ice;
};

// Explicit CatchmentGrid / parent-basin river-crossing, outlet, discharge, and sediment contract.
// Re-publishable by a parent basin/region when impoundment, damming, or breach modifies downstream flow.
struct RiverCrossingContract {
    uint64_t reachId{};
    uint64_t revision{};
    geometry::Vec3 crossingDir{};
    double waterSurfaceElevationM{};
    double bedElevationM{};
    double dischargeM3Yr{};
    hydrology::SedimentClassBudget sedimentBudgetM3{};
    bool isMarineOutlet{};
    bool impounded{};
    bool isBoundaryInflow{};
    int32_t downstreamCell{-1};
    geometry::Vec3 downstreamDir{};
};

// Prebuilt immutable snapshot blocks staged before swapping committed Planet state.
struct StagedSnapshotBlocks {
    uint64_t revision{};
    std::shared_ptr<const MaterialMemoryBlock> materialMemory;
    std::shared_ptr<const StructuralMemoryBlock> structuralMemory;
    std::shared_ptr<const ProcessMemoryBlock> processMemory;
    std::shared_ptr<const ProcessMemoryBlock> intervalMeanProcessMemory;
    std::shared_ptr<const std::vector<RiverCrossingContract>> riverCrossings;
    std::shared_ptr<const std::vector<RiverCrossingContract>> intervalMeanRiverCrossings;
};

// Immutable, cheap-to-share planetary snapshot for rolling history ring buffers and async tile workers.
struct WorldSnapshot {
    SnapshotMetadata metadata{};
    PlanetSummary summary{};
    std::shared_ptr<const MaterialMemoryBlock> materialMemory;
    std::shared_ptr<const StructuralMemoryBlock> structuralMemory;
    std::shared_ptr<const ProcessMemoryBlock> processMemory;
    std::shared_ptr<const std::vector<RiverCrossingContract>> riverCrossings;
};

// Regional cascade patch projecting planetary material, structural, process, and fluvial contracts
// into a bounded spherical footprint for Region -> Local -> Site -> Voxel refinement.
struct RegionalFieldPatch {
    SnapshotMetadata metadata{};
    geometry::Vec3 centerDir{};
    double radiusM{};
    double meanElevationM{};
    double seaLevelM{};
    double meanTemperatureK{};
    double meanPrecipitation{};
    double totalRunoffM3Yr{};
    terrain::StructuralContract structural{};
    std::vector<tectonics::StratigraphicUnit> stratigraphicUnits;
    std::vector<tectonics::AdvectedFault> nearbyFaults;
    std::vector<RiverCrossingContract> riverCrossings;
    std::shared_ptr<const MaterialMemoryBlock> materialMemory;
    std::shared_ptr<const StructuralMemoryBlock> structuralMemory;
    std::shared_ptr<const ProcessMemoryBlock> processMemory;
};

} // namespace derivean::planet
