#include "planet/fn/WorldSnapshot.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "terrain/fn/StructuralQuery.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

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

StagedSnapshotBlocks prepareWorldSnapshotBlocks(const Planet& p, uint64_t rev) {
    return StagedSnapshotBlocks{
        .revision = rev,
        .materialMemory = buildMaterialBlock(p, rev),
        .structuralMemory = buildStructuralBlock(p, rev),
        .processMemory = buildProcessBlock(p, rev),
        .riverCrossings = buildPlanetRiverCrossings(p, rev),
    };
}

void applyWorldSnapshotBlocks(World& world, StagedSnapshotBlocks&& blocks) noexcept {
    world.cachedMaterialMemory = std::move(blocks.materialMemory);
    world.cachedStructuralMemory = std::move(blocks.structuralMemory);
    world.cachedProcessMemory = std::move(blocks.processMemory);
    world.cachedRiverCrossings = std::move(blocks.riverCrossings);
    world.cachedSnapshotRevision = blocks.revision;
}

WorldSnapshot currentWorldSnapshot(const World& world, FieldValidityKind validityKind) {
    WorldSnapshot snap{};
    snap.metadata = buildMetadata(world, -1.0, validityKind);
    snap.summary = summarizePlanet(world.planet);
    if (world.cachedSnapshotRevision == world.snapshotRevision && world.cachedMaterialMemory) {
        snap.materialMemory = world.cachedMaterialMemory;
        snap.structuralMemory = world.cachedStructuralMemory;
        snap.processMemory = world.cachedProcessMemory;
        snap.riverCrossings = world.cachedRiverCrossings;
    } else {
        auto blocks = prepareWorldSnapshotBlocks(world.planet, world.snapshotRevision);
        snap.materialMemory = std::move(blocks.materialMemory);
        snap.structuralMemory = std::move(blocks.structuralMemory);
        snap.processMemory = std::move(blocks.processMemory);
        snap.riverCrossings = std::move(blocks.riverCrossings);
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
    auto nextList = std::make_shared<std::vector<RiverCrossingContract>>(*world.cachedRiverCrossings);
    const uint64_t nextRev = world.snapshotRevision + 1;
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
    // Keep immutable material/structural/process blocks shared; swap only the crossing block atomically.
    world.snapshotRevision = nextRev;
    world.cachedRiverCrossings = std::move(nextList);
    world.cachedSnapshotRevision = nextRev;
}

RegionalFieldPatch sampleRegionalPatch(World& world, geometry::Vec3 centerDir, double radiusM,
                                       double requestedTimeYears, FieldValidityKind validityKind) {
    return sampleRegionalPatch(static_cast<const World&>(world), centerDir, radiusM, requestedTimeYears, validityKind);
}

RegionalFieldPatch sampleRegionalPatch(const World& world, geometry::Vec3 centerDir, double radiusM,
                                       double requestedTimeYears, FieldValidityKind validityKind) {
    RegionalFieldPatch patch{};
    patch.metadata = buildMetadata(world, requestedTimeYears, validityKind);
    patch.radiusM = std::max(0.0, radiusM);
    if (patch.metadata.temporalStatus != SnapshotTemporalStatus::Valid) return patch;

    const WorldSnapshot snap = currentWorldSnapshot(world, validityKind);
    patch.seaLevelM = snap.summary.seaLevel;
    patch.materialMemory = snap.materialMemory;
    patch.structuralMemory = snap.structuralMemory;
    patch.processMemory = snap.processMemory;

    const Planet& p = world.planet;
    if (!p.grid || geometry::dot(centerDir, centerDir) <= 1e-30) return patch;
    const geometry::Vec3 center = geometry::normalized(centerDir);
    patch.centerDir = center;
    patch.structural = terrain::sampleStructuralContract(planetTerrainContext(p), center);
    // Derive patch.stratigraphicUnits from the truncation-guarded StructuralContract stack
    // (never copy raw nearest-cell strata that bypass the non-regenerating erodedWeight >= 0.5 guard).
    const uint8_t strataN = std::min<uint8_t>(patch.structural.strataCount, uint8_t(tectonics::MaxStratigraphicUnits));
    patch.stratigraphicUnits.reserve(strataN);
    for (uint8_t u = 0; u < strataN; ++u)
        patch.stratigraphicUnits.push_back(patch.structural.strata[u]);
    const grid::TriangleSample tri = grid::locateTriangle(*p.grid, center);
    const double arcRad = std::min(3.14159265358979323846, patch.radiusM / geometry::PlanetRadius);
    const double cosRad = core::exact::cos(arcRad);
    double wSum = 0.0, elevSum = 0.0, tempSum = 0.0, precSum = 0.0, runoffSum = 0.0;
    const size_t n = size_t(p.grid->cells);
    for (size_t i = 0; i < n; ++i) {
        if (geometry::dot(p.grid->centre[i], center) < cosRad) continue;
        const double w = p.grid->area[i];
        wSum += w;
        if (i < p.topography.elevation.size()) elevSum += w * double(p.topography.elevation[i]);
        if (i < p.climate.temperature.size()) tempSum += w * double(p.climate.temperature[i]);
        if (i < p.climate.precipitation.size()) precSum += w * double(p.climate.precipitation[i]);
        if (i < p.hydrology.riverDischarge.size()) runoffSum += double(p.hydrology.riverDischarge[i]);
    }
    if (wSum > 0.0) {
        patch.meanElevationM = elevSum / wSum;
        patch.meanTemperatureK = tempSum / wSum;
        patch.meanPrecipitation = precSum / wSum;
        patch.totalRunoffM3Yr = runoffSum;
    } else {
        // Sub-grid-spacing footprints (Region/Local/Site) fall back cleanly to barycentric interpolation.
        if (p.topography.elevation.size() == n) patch.meanElevationM = grid::sampleField(p.topography.elevation, tri);
        patch.meanTemperatureK = p.climate.temperature.size() == n
            ? grid::sampleField(p.climate.temperature, tri)
            : p.climate.surfaceKelvin;
        if (p.climate.precipitation.size() == n) patch.meanPrecipitation = grid::sampleField(p.climate.precipitation, tri);
        if (p.hydrology.riverDischarge.size() == n) patch.totalRunoffM3Yr = grid::sampleField(p.hydrology.riverDischarge, tri);
    }
    for (const auto& fault : p.tectonics.fabric.faults) {
        const geometry::Vec3 sum = fault.pA + fault.pB;
        const bool midInside = geometry::dot(sum, sum) > 1e-12
            && geometry::dot(geometry::normalized(sum), center) >= cosRad;
        if (midInside || geometry::dot(fault.pA, center) >= cosRad || geometry::dot(fault.pB, center) >= cosRad) {
            patch.nearbyFaults.push_back(fault);
        }
    }
    if (snap.riverCrossings) {
        collectPatchBoundaryRiverCrossings(p, *snap.riverCrossings, center, cosRad, patch.riverCrossings);
    }
    return patch;
}

} // namespace derivean::planet
