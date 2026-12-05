#include "planet/fn/WorldSnapshot.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "planet/fn/Checkpoint.hpp"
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

std::shared_ptr<const std::vector<RiverCrossingContract>> buildRiverCrossings(const Planet& p, uint64_t rev) {
    auto list = std::make_shared<std::vector<RiverCrossingContract>>();
    if (!p.grid) return list;
    const size_t n = size_t(p.grid->cells);
    const bool hasQ = p.hydrology.riverDischarge.size() == n;
    const bool hasMouth = p.hydrology.mouthDischargeM3Yr.size() == n;
    const bool hasSed = p.hydrology.sedimentBudgetM3.size() == n;
    const bool hasElev = p.topography.elevation.size() == n;
    const bool hasRiverLvl = p.hydrology.riverLevel.size() == n;
    if (!hasQ && !hasMouth) return list;
    for (size_t i = 0; i < n; ++i) {
        const double mouthQ = hasMouth ? p.hydrology.mouthDischargeM3Yr[i] : 0.0;
        const double chanQ = hasQ ? double(p.hydrology.riverDischarge[i]) : 0.0;
        const double q = mouthQ > 0.0 ? mouthQ : chanQ;
        if (q <= 0.0) continue;
        const double bed = hasElev ? double(p.topography.elevation[i]) : 0.0;
        const double waterLvl = (hasRiverLvl && p.hydrology.riverLevel[i] > float(bed))
            ? double(p.hydrology.riverLevel[i])
            : std::max(bed, p.ocean.seaLevel);
        RiverCrossingContract c{};
        c.reachId = uint64_t(i + 1);
        c.revision = rev;
        c.crossingDir = p.grid->centre[i];
        c.waterSurfaceElevationM = waterLvl;
        c.bedElevationM = bed;
        c.dischargeM3Yr = q;
        if (hasSed) c.sedimentBudgetM3 = p.hydrology.sedimentBudgetM3[i];
        c.isMarineOutlet = mouthQ > 0.0;
        list->push_back(c);
    }
    return list;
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
    m.snapshotRevision = world.snapshotRevision;
    m.physicsModelVersion = PhysicsModelVersion;
    m.gridSpec = planetGridSpec(world.planet);
    return m;
}

} // namespace

WorldSnapshot publishWorldSnapshot(World& world, FieldValidityKind validityKind) {
    if (world.cachedSnapshotRevision != world.snapshotRevision || !world.cachedMaterialMemory) {
        const uint64_t rev = world.snapshotRevision;
        world.cachedMaterialMemory = buildMaterialBlock(world.planet, rev);
        world.cachedStructuralMemory = buildStructuralBlock(world.planet, rev);
        world.cachedProcessMemory = buildProcessBlock(world.planet, rev);
        world.cachedRiverCrossings = buildRiverCrossings(world.planet, rev);
        world.cachedSnapshotRevision = rev;
    }
    return publishWorldSnapshot(static_cast<const World&>(world), validityKind);
}

WorldSnapshot publishWorldSnapshot(const World& world, FieldValidityKind validityKind) {
    WorldSnapshot snap{};
    snap.metadata = buildMetadata(world, -1.0, validityKind);
    snap.summary = summarizePlanet(world.planet);
    if (world.cachedSnapshotRevision == world.snapshotRevision && world.cachedMaterialMemory) {
        snap.materialMemory = world.cachedMaterialMemory;
        snap.structuralMemory = world.cachedStructuralMemory;
        snap.processMemory = world.cachedProcessMemory;
        snap.riverCrossings = world.cachedRiverCrossings;
    } else {
        const uint64_t rev = world.snapshotRevision;
        snap.materialMemory = buildMaterialBlock(world.planet, rev);
        snap.structuralMemory = buildStructuralBlock(world.planet, rev);
        snap.processMemory = buildProcessBlock(world.planet, rev);
        snap.riverCrossings = buildRiverCrossings(world.planet, rev);
    }
    return snap;
}

void republishRiverCrossing(World& world, const RiverCrossingContract& updated) {
    (void)publishWorldSnapshot(world);
    auto nextList = std::make_shared<std::vector<RiverCrossingContract>>(*world.cachedRiverCrossings);
    const uint64_t nextRev = ++world.snapshotRevision;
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
    // Keep immutable material/structural/process blocks shared; swap only the crossing block.
    world.cachedRiverCrossings = std::move(nextList);
    world.cachedSnapshotRevision = nextRev;
}

RegionalFieldPatch sampleRegionalPatch(World& world, geometry::Vec3 centerDir, double radiusM,
                                       double requestedTimeYears, FieldValidityKind validityKind) {
    (void)publishWorldSnapshot(world, validityKind);
    return sampleRegionalPatch(static_cast<const World&>(world), centerDir, radiusM, requestedTimeYears, validityKind);
}

RegionalFieldPatch sampleRegionalPatch(const World& world, geometry::Vec3 centerDir, double radiusM,
                                       double requestedTimeYears, FieldValidityKind validityKind) {
    const WorldSnapshot snap = publishWorldSnapshot(world, validityKind);
    RegionalFieldPatch patch{};
    patch.metadata = buildMetadata(world, requestedTimeYears, validityKind);
    patch.radiusM = std::max(0.0, radiusM);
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
        for (const auto& rc : *snap.riverCrossings) {
            if (geometry::dot(rc.crossingDir, center) >= cosRad) patch.riverCrossings.push_back(rc);
        }
    }
    return patch;
}

} // namespace derivean::planet
