#include "planet/fn/WorldSnapshot.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "grid/type/PlanetaryGrids.hpp"
#include "planet/fn/PlanetInternal.hpp"
#include "terrain/fn/StructuralQuery.hpp"
#include "terrain/type/TerrainContext.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::planet {
namespace {

terrain::TerrainContext snapshotStructuralContext(const grid::IcoGrid& grid, const WorldSnapshot& snap) noexcept {
    static const tectonics::CrustState EmptyCrust{};
    static const rheology::LidState EmptyLid{};
    static const isostasy::TopographyState EmptyTopo{};
    static const ocean::OceanState EmptyOcean{};
    static const hydrology::HydrologyState EmptyHydro{};
    static const weather::ClimateState EmptyClimate{};
    static const impacts::ImpactState EmptyImpacts{};
    return terrain::TerrainContext{
        .grid = grid,
        .crust = snap.materialMemory ? snap.materialMemory->crust : EmptyCrust,
        .lid = EmptyLid,
        .topography = EmptyTopo,
        .ocean = EmptyOcean,
        .hydrology = EmptyHydro,
        .climate = EmptyClimate,
        .impacts = EmptyImpacts,
        .seed = snap.summary.seed,
        .time = snap.metadata.committedGeologyTimeYears,
        .primitiveSilicaMassFraction = snap.materialMemory
            ? snap.materialMemory->primitiveSilicaMassFraction
            : snap.summary.primitiveSilicaMassFraction,
        .structuralFabric = snap.structuralMemory ? &snap.structuralMemory->fabric : nullptr,
        .ice = snap.processMemory ? &snap.processMemory->ice : nullptr,
    };
}

} // namespace

RegionalFieldPatch sampleRegionalPatch(const WorldSnapshot& snap, geometry::Vec3 centerDir, double radiusM,
                                       double requestedTimeYears) {
    RegionalFieldPatch patch{};
    patch.metadata = snap.metadata;
    patch.radiusM = std::max(0.0, radiusM);
    if (requestedTimeYears >= 0.0) {
        patch.metadata.requestedTimeYears = requestedTimeYears;
        if (requestedTimeYears < patch.metadata.validity.startYears) {
            patch.metadata.temporalStatus = SnapshotTemporalStatus::OutOfValidityInterval;
        }
    }
    if (patch.metadata.temporalStatus != SnapshotTemporalStatus::Valid) return patch;

    patch.seaLevelM = snap.processMemory ? snap.processMemory->seaLevelM : snap.summary.seaLevel;
    patch.materialMemory = snap.materialMemory;
    patch.structuralMemory = snap.structuralMemory;
    patch.processMemory = snap.processMemory;

    if (geometry::dot(centerDir, centerDir) <= 1e-30) return patch;
    const auto grid = grid::cachedIcoGrid(snap.metadata.gridSpec.tectonicLevel);
    if (!grid) return patch;

    const geometry::Vec3 center = geometry::normalized(centerDir);
    patch.centerDir = center;
    patch.structural = terrain::sampleStructuralContract(snapshotStructuralContext(*grid, snap), center);
    // Derive patch.stratigraphicUnits from the truncation-guarded StructuralContract stack
    // (never copy raw nearest-cell strata that bypass the non-regenerating erodedWeight >= 0.5 guard).
    const uint8_t strataN = std::min<uint8_t>(patch.structural.strataCount, uint8_t(tectonics::MaxStratigraphicUnits));
    patch.stratigraphicUnits.reserve(strataN);
    for (uint8_t u = 0; u < strataN; ++u)
        patch.stratigraphicUnits.push_back(patch.structural.strata[u]);

    const grid::TriangleSample tri = grid::locateTriangle(*grid, center);
    const double arcRad = std::min(3.14159265358979323846, patch.radiusM / geometry::PlanetRadius);
    const double cosRad = core::exact::cos(arcRad);
    const size_t n = size_t(grid->cells);

    if (const auto* proc = snap.processMemory.get()) {
        double wSum = 0.0, elevSum = 0.0, tempSum = 0.0, precSum = 0.0;
        for (size_t i = 0; i < n; ++i) {
            if (geometry::dot(grid->centre[i], center) < cosRad) continue;
            const double w = grid->area[i];
            wSum += w;
            if (i < proc->elevationM.size()) elevSum += w * double(proc->elevationM[i]);
            if (i < proc->temperatureK.size()) tempSum += w * double(proc->temperatureK[i]);
            if (i < proc->precipitation.size()) precSum += w * double(proc->precipitation[i]);
        }
        if (wSum > 0.0) {
            patch.meanElevationM = elevSum / wSum;
            patch.meanTemperatureK = tempSum / wSum;
            patch.meanPrecipitation = precSum / wSum;
        } else {
            // Sub-grid-spacing footprints (Region/Local/Site) fall back cleanly to barycentric interpolation.
            if (proc->elevationM.size() == n) patch.meanElevationM = grid::sampleField(proc->elevationM, tri);
            patch.meanTemperatureK = proc->temperatureK.size() == n
                ? grid::sampleField(proc->temperatureK, tri)
                : proc->surfaceKelvin;
            if (proc->precipitation.size() == n) patch.meanPrecipitation = grid::sampleField(proc->precipitation, tri);
        }
    }

    if (const auto* struc = snap.structuralMemory.get()) {
        for (const auto& fault : struc->fabric.faults) {
            const geometry::Vec3 sum = fault.pA + fault.pB;
            const bool midInside = geometry::dot(sum, sum) > 1e-12
                && geometry::dot(geometry::normalized(sum), center) >= cosRad;
            if (midInside || geometry::dot(fault.pA, center) >= cosRad || geometry::dot(fault.pB, center) >= cosRad) {
                patch.nearbyFaults.push_back(fault);
            }
        }
    }

    if (snap.riverCrossings) {
        collectPatchBoundaryRiverCrossings(*grid, *snap.riverCrossings, center, cosRad,
                                           patch.riverCrossings, &patch.totalRunoffM3Yr);
    }
    return patch;
}

} // namespace derivean::planet
