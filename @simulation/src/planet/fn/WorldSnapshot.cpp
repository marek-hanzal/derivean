#include "planet/fn/WorldSnapshot.hpp"

#include "astronomy/constant/Sky.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/PlanetInternal.hpp"

#include <algorithm>
#include <utility>
#include <vector>

namespace derivean::planet {
namespace {

std::shared_ptr<const MaterialMemoryBlock> buildMaterialBlock(const Planet& p, uint64_t rev) {
    auto b = std::make_shared<MaterialMemoryBlock>();
    b->revision = rev;
    b->primitiveSilicaMassFraction = p.primitiveSilicaMassFraction;
    b->crust = p.crust;
    b->stratigraphy.reserve(p.tectonics.fabric.cells.size());
    for (const auto& cell : p.tectonics.fabric.cells) {
        b->stratigraphy.push_back(CellStratigraphy{
            cell.strata, cell.strataCount, cell.erodedStrataTopM,
            cell.truncatedUnitId, cell.truncatedAgeYears});
    }
    return b;
}

std::shared_ptr<const StructuralMemoryBlock> buildStructuralBlock(const Planet& p, uint64_t rev) {
    auto b = std::make_shared<StructuralMemoryBlock>();
    b->revision = rev;
    b->fabric = p.tectonics.fabric;
    return b;
}

std::shared_ptr<const ProcessMemoryBlock> buildProcessBlock(const Planet& p, uint64_t rev) {
    auto b = std::make_shared<ProcessMemoryBlock>();
    b->revision = rev;
    b->seaLevelM = p.ocean.seaLevel;
    b->surfaceKelvin = p.climate.surfaceKelvin;
    b->co2Bar = p.state.co2Bar;
    b->elevationM = p.topography.elevation;
    b->temperatureK = p.climate.temperature;
    b->precipitation = p.climate.precipitation;
    b->riverDischargeM3Yr = p.hydrology.riverDischarge;
    b->mouthDischargeM3Yr = p.hydrology.mouthDischargeM3Yr;
    b->sedimentBudgetM3 = p.hydrology.sedimentBudgetM3;
    b->landformExchange = p.hydrology.landformExchange;
    b->ice = p.ice;
    return b;
}

std::vector<float> midpointFloats(const std::vector<float>& a, const std::vector<float>& b) {
    if (a.size() != b.size()) return b;
    std::vector<float> out(b.size());
    for (size_t i = 0; i < b.size(); ++i) out[i] = float(0.5 * (double(a[i]) + double(b[i])));
    return out;
}

std::vector<double> midpointDoubles(const std::vector<double>& a, const std::vector<double>& b) {
    if (a.size() != b.size()) return b;
    std::vector<double> out(b.size());
    for (size_t i = 0; i < b.size(); ++i) out[i] = 0.5 * (a[i] + b[i]);
    return out;
}

std::shared_ptr<const ProcessMemoryBlock> buildIntervalMeanProcessBlock(
    const Planet& prev, const Planet& curr, uint64_t rev) {
    auto b = std::make_shared<ProcessMemoryBlock>();
    b->revision = rev;
    b->seaLevelM = 0.5 * (prev.ocean.seaLevel + curr.ocean.seaLevel);
    b->surfaceKelvin = 0.5 * (prev.climate.surfaceKelvin + curr.climate.surfaceKelvin);
    b->co2Bar = 0.5 * (prev.state.co2Bar + curr.state.co2Bar);
    b->elevationM = midpointFloats(prev.topography.elevation, curr.topography.elevation);
    b->temperatureK = midpointFloats(prev.climate.temperature, curr.climate.temperature);
    b->precipitation = midpointFloats(prev.climate.precipitation, curr.climate.precipitation);
    b->riverDischargeM3Yr = midpointFloats(prev.hydrology.riverDischarge, curr.hydrology.riverDischarge);
    b->mouthDischargeM3Yr = midpointDoubles(prev.hydrology.mouthDischargeM3Yr, curr.hydrology.mouthDischargeM3Yr);
    // Step-integrated fluvial budgets and landform exchanges already represent the [prev, curr] interval.
    b->sedimentBudgetM3 = curr.hydrology.sedimentBudgetM3;
    b->landformExchange = curr.hydrology.landformExchange;
    b->ice = curr.ice;
    b->ice.thicknessM = midpointFloats(prev.ice.thicknessM, curr.ice.thicknessM);
    return b;
}

SnapshotMetadata buildMetadata(const World& world, double requestedTimeYears, FieldValidityKind kind) noexcept {
    SnapshotMetadata m{};
    const double committed = world.planet.time;
    const double calendarPendingYr = world.geologyOriginInitialized
        ? std::max(0.0, (world.instant.seconds - world.geologyOriginSeconds) / astronomy::JulianYear)
        : world.planet.pendingYears;
    m.requestedTimeYears = requestedTimeYears >= 0.0 ? requestedTimeYears : (committed + calendarPendingYr);
    m.committedGeologyTimeYears = committed;
    m.atmosphericStateTimeSeconds = world.air.timeSeconds;
    const double startYr = kind == FieldValidityKind::IntervalMean ? world.previousGeologyTimeYears : committed;
    m.validity = FieldValidityInterval{std::min(startYr, committed), committed, kind};
    if (requestedTimeYears >= 0.0 && requestedTimeYears < m.validity.startYears) {
        m.temporalStatus = SnapshotTemporalStatus::OutOfValidityInterval;
    }
    m.snapshotRevision = world.snapshotRevision;
    m.physicsModelVersion = PhysicsModelVersion;
    m.gridSpec = planetGridSpec(world.planet);
    return m;
}

} // namespace

StagedSnapshotBlocks prepareWorldSnapshotBlocks(const Planet& p, uint64_t rev, const Planet* prevPlanet) {
    auto process = buildProcessBlock(p, rev);
    auto crossings = buildPlanetRiverCrossings(p, rev);
    const bool hasInterval = prevPlanet && prevPlanet->time < p.time;
    auto intervalMean = hasInterval ? buildIntervalMeanProcessBlock(*prevPlanet, p, rev) : process;
    auto intervalMeanCrossings = hasInterval
        ? buildIntervalMeanRiverCrossings(*prevPlanet, p, rev, *crossings)
        : crossings;
    return StagedSnapshotBlocks{
        .revision = rev,
        .materialMemory = buildMaterialBlock(p, rev),
        .structuralMemory = buildStructuralBlock(p, rev),
        .processMemory = std::move(process),
        .intervalMeanProcessMemory = std::move(intervalMean),
        .riverCrossings = std::move(crossings),
        .intervalMeanRiverCrossings = std::move(intervalMeanCrossings),
    };
}

void applyWorldSnapshotBlocks(World& world, StagedSnapshotBlocks&& blocks) noexcept {
    world.cachedMaterialMemory = std::move(blocks.materialMemory);
    world.cachedStructuralMemory = std::move(blocks.structuralMemory);
    world.cachedProcessMemory = std::move(blocks.processMemory);
    world.cachedIntervalMeanProcessMemory = std::move(blocks.intervalMeanProcessMemory);
    world.cachedRiverCrossings = std::move(blocks.riverCrossings);
    world.cachedIntervalMeanRiverCrossings = std::move(blocks.intervalMeanRiverCrossings);
    world.cachedSnapshotRevision = blocks.revision;
    world.volcanicMaterialDirty = false;
}

void refreshWorldVolcanicMaterialSnapshot(World& world) {
    if (!world.volcanicMaterialDirty) ++world.snapshotRevision;
    world.volcanicMaterialDirty = false;
    if (world.cachedMaterialMemory && world.cachedSnapshotRevision + 1 == world.snapshotRevision) {
        world.cachedMaterialMemory = buildMaterialBlock(world.planet, world.snapshotRevision);
        world.cachedSnapshotRevision = world.snapshotRevision;
    }
}

void flushWorldVolcanicMaterialSnapshot(World& world) {
    if (!world.volcanicMaterialDirty) return;
    refreshWorldVolcanicMaterialSnapshot(world);
}

WorldSnapshot currentWorldSnapshot(const World& world, FieldValidityKind validityKind) {
    WorldSnapshot snap{};
    snap.metadata = buildMetadata(world, -1.0, validityKind);
    snap.summary = summarizePlanet(world.planet);
    if (world.cachedSnapshotRevision == world.snapshotRevision && world.cachedMaterialMemory) {
        snap.materialMemory = world.cachedMaterialMemory;
        snap.structuralMemory = world.cachedStructuralMemory;
        snap.processMemory = (validityKind == FieldValidityKind::IntervalMean && world.cachedIntervalMeanProcessMemory)
            ? world.cachedIntervalMeanProcessMemory
            : world.cachedProcessMemory;
        snap.riverCrossings = (validityKind == FieldValidityKind::IntervalMean && world.cachedIntervalMeanRiverCrossings)
            ? world.cachedIntervalMeanRiverCrossings
            : world.cachedRiverCrossings;
    } else {
        auto blocks = prepareWorldSnapshotBlocks(world.planet, world.snapshotRevision);
        snap.materialMemory = std::move(blocks.materialMemory);
        snap.structuralMemory = std::move(blocks.structuralMemory);
        snap.processMemory = validityKind == FieldValidityKind::IntervalMean
            ? std::move(blocks.intervalMeanProcessMemory)
            : std::move(blocks.processMemory);
        snap.riverCrossings = validityKind == FieldValidityKind::IntervalMean
            ? std::move(blocks.intervalMeanRiverCrossings)
            : std::move(blocks.riverCrossings);
    }
    if (validityKind == FieldValidityKind::IntervalMean && snap.processMemory) {
        snap.summary.surfaceKelvin = snap.processMemory->surfaceKelvin;
        snap.summary.seaLevel = snap.processMemory->seaLevelM;
        snap.summary.co2Bar = snap.processMemory->co2Bar;
    }
    return snap;
}

WorldSnapshot publishWorldSnapshot(const World& world, FieldValidityKind validityKind) {
    return currentWorldSnapshot(world, validityKind);
}

WorldSnapshot publishWorldSnapshot(World& world, FieldValidityKind validityKind) {
    if (world.cachedSnapshotRevision != world.snapshotRevision || !world.cachedMaterialMemory) {
        applyWorldSnapshotBlocks(world, prepareWorldSnapshotBlocks(world.planet, world.snapshotRevision));
    }
    return currentWorldSnapshot(static_cast<const World&>(world), validityKind);
}

void republishRiverCrossing(World& world, const RiverCrossingContract& updated) {
    if (world.cachedSnapshotRevision != world.snapshotRevision || !world.cachedMaterialMemory) {
        applyWorldSnapshotBlocks(world, prepareWorldSnapshotBlocks(world.planet, world.snapshotRevision));
    }
    const uint64_t nextRev = world.snapshotRevision + 1;
    auto nextList = std::make_shared<std::vector<RiverCrossingContract>>(*world.cachedRiverCrossings);
    RiverCrossingContract entry = updated;
    entry.revision = nextRev;
    bool replaced = false;
    for (auto& existing : *nextList) {
        if (existing.reachId == entry.reachId) {
            existing = entry;
            replaced = true;
            break;
        }
    }
    if (!replaced) nextList->push_back(entry);
    // Keep immutable material/structural/process blocks and any sealed historical IntervalMean
    // block intact; swap only the instantaneous crossing block atomically.
    const bool sealedHistoricalInterval = world.previousGeologyTimeYears < world.planet.time
        && world.cachedIntervalMeanRiverCrossings != nullptr;
    world.snapshotRevision = nextRev;
    world.cachedRiverCrossings = std::move(nextList);
    if (!sealedHistoricalInterval) {
        world.cachedIntervalMeanRiverCrossings = world.cachedRiverCrossings;
    }
    world.cachedSnapshotRevision = nextRev;
}

RegionalFieldPatch sampleRegionalPatch(World& world, geometry::Vec3 centerDir, double radiusM,
                                       double requestedTimeYears, FieldValidityKind validityKind) {
    return sampleRegionalPatch(static_cast<const World&>(world), centerDir, radiusM, requestedTimeYears, validityKind);
}

RegionalFieldPatch sampleRegionalPatch(const World& world, geometry::Vec3 centerDir, double radiusM,
                                       double requestedTimeYears, FieldValidityKind validityKind) {
    const SnapshotMetadata meta = buildMetadata(world, requestedTimeYears, validityKind);
    if (meta.temporalStatus != SnapshotTemporalStatus::Valid) {
        RegionalFieldPatch patch{};
        patch.metadata = meta;
        patch.radiusM = std::max(0.0, radiusM);
        return patch;
    }
    WorldSnapshot snap = currentWorldSnapshot(world, validityKind);
    snap.metadata = meta;
    return sampleRegionalPatch(snap, centerDir, radiusM, requestedTimeYears);
}

} // namespace derivean::planet
