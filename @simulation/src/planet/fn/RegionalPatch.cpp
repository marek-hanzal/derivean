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
#include <numbers>

namespace derivean::planet {
namespace {

struct CapChord {
    bool hasEnter{};
    bool hasExit{};
    geometry::Vec3 enterDir{};
    geometry::Vec3 exitDir{};
};

// Exact spherical minor great-circle segment [p, q] intersection with cap {x : dot(x, center) >= cosRad}.
CapChord intersectGeodesicWithCap(geometry::Vec3 p, geometry::Vec3 q,
                                  geometry::Vec3 center, double cosRad) noexcept {
    CapChord hit{};
    const double cosTheta = std::clamp(geometry::dot(p, q), -1.0, 1.0);
    const geometry::Vec3 perp = q - p * cosTheta;
    const double sinTheta = geometry::length(perp);
    if (!(sinTheta > 1.0e-15)) return hit;
    const geometry::Vec3 u = perp * (1.0 / sinTheta);
    const double theta = core::exact::atan2(sinTheta, cosTheta);
    const double a = geometry::dot(p, center);
    const double b = geometry::dot(u, center);
    const double m = std::sqrt(a * a + b * b);
    if (!(m > 1.0e-15) || m <= cosRad) return hit;
    const double phi = core::exact::atan2(b, a);
    const double delta = core::exact::acos(std::clamp(cosRad / m, -1.0, 1.0));
    if (!(delta > 0.0)) return hit;
    const auto wrapInSegment = [&](double t) noexcept -> double {
        constexpr double TwoPi = 2.0 * std::numbers::pi;
        if (t < -1.0e-12) t += TwoPi;
        else if (t > theta + 1.0e-12 && t - TwoPi >= -1.0e-12) t -= TwoPi;
        return t;
    };
    const auto pointAt = [&](double t) noexcept {
        return geometry::normalized(p * core::exact::cos(t) + u * core::exact::sin(t));
    };
    const double tEnter = wrapInSegment(phi - delta);
    const double tExit = wrapInSegment(phi + delta);
    if (tEnter > 0.0 && tEnter < theta) {
        hit.hasEnter = true;
        hit.enterDir = pointAt(tEnter);
    }
    if (tExit > 0.0 && tExit < theta) {
        hit.hasExit = true;
        hit.exitDir = pointAt(tExit);
    }
    return hit;
}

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

void collectPatchBoundaryRiverCrossings(const grid::IcoGrid& g,
                                        std::span<const RiverCrossingContract> allCrossings,
                                        geometry::Vec3 center, double cosRad,
                                        std::vector<RiverCrossingContract>& out,
                                        double* netOutflowM3Yr) {
    const size_t n = size_t(g.cells);
    std::vector<uint8_t> activeCell(n, 0);
    for (const auto& rc : allCrossings) {
        if (rc.reachId >= 1 && rc.reachId <= uint64_t(n) && rc.dischargeM3Yr > 0.0)
            activeCell[size_t(rc.reachId - 1)] = 1;
    }
    const auto isInside = [&](int32_t cell) noexcept {
        return cell >= 0 && size_t(cell) < n && geometry::dot(g.centre[size_t(cell)], center) >= cosRad;
    };

    double outflowSum = 0.0;
    for (const auto& rc : allCrossings) {
        const bool cellIn = geometry::dot(rc.crossingDir, center) >= cosRad;
        // Custom/republished crossings outside grid reachId range 1..n.
        if (rc.reachId == 0 || rc.reachId > uint64_t(n)) {
            if (cellIn) {
                out.push_back(rc);
                outflowSum += rc.dischargeM3Yr;
            }
            continue;
        }
        const int32_t down = rc.downstreamCell;
        const bool downValid = down >= 0 && size_t(down) < n;
        const bool downActive = downValid && activeCell[size_t(down)] != 0;
        const bool downIn = downValid && isInside(down);

        // Marine outlets, impounded reaches, or Priority-Flood terminals inside the patch.
        if (cellIn && (rc.isMarineOutlet || rc.impounded || !downValid || !downActive)) {
            out.push_back(rc);
            outflowSum += rc.dischargeM3Yr;
            continue;
        }
        // Outflow crossing: active reach inside the patch discharging outside the patch.
        if (cellIn && downValid && !downIn) {
            RiverCrossingContract exitC = rc;
            const CapChord hit = intersectGeodesicWithCap(rc.crossingDir, rc.downstreamDir, center, cosRad);
            if (hit.hasExit) exitC.crossingDir = hit.exitDir;
            exitC.isBoundaryInflow = false;
            out.push_back(exitC);
            outflowSum += rc.dischargeM3Yr;
            continue;
        }
        // Inflow crossing: active reach outside the patch discharging directly into the patch.
        if (!cellIn && downValid && downIn) {
            RiverCrossingContract enterC = rc;
            const CapChord hit = intersectGeodesicWithCap(rc.crossingDir, rc.downstreamDir, center, cosRad);
            enterC.crossingDir = hit.hasEnter ? hit.enterDir : rc.downstreamDir;
            enterC.isBoundaryInflow = true;
            out.push_back(enterC);
            outflowSum -= rc.dischargeM3Yr;
            continue;
        }
        // Through-crossing: both endpoints outside the patch, geodesic edge [cell, down] enters & exits cap.
        if (!cellIn && downValid && !downIn) {
            const CapChord hit = intersectGeodesicWithCap(rc.crossingDir, rc.downstreamDir, center, cosRad);
            if (hit.hasEnter && hit.hasExit) {
                RiverCrossingContract enterC = rc;
                enterC.crossingDir = hit.enterDir;
                enterC.isBoundaryInflow = true;
                out.push_back(enterC);
                RiverCrossingContract exitC = rc;
                exitC.crossingDir = hit.exitDir;
                exitC.isBoundaryInflow = false;
                out.push_back(exitC);
                // Exact through-reach flux conservation: exit (+Q) - entry (-Q) == 0 net patch runoff.
            }
        }
    }
    if (netOutflowM3Yr) *netOutflowM3Yr = outflowSum;
}

void collectPatchBoundaryRiverCrossings(const Planet& p, std::span<const RiverCrossingContract> allCrossings,
                                        geometry::Vec3 center, double cosRad,
                                        std::vector<RiverCrossingContract>& out) {
    if (!p.grid) return;
    collectPatchBoundaryRiverCrossings(*p.grid, allCrossings, center, cosRad, out, nullptr);
}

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
    const uint8_t strataN = std::min<uint8_t>(patch.structural.strataCount, uint8_t(tectonics::MaxStratigraphicUnits));
    patch.stratigraphicUnits.reserve(strataN);
    for (uint8_t u = 0; u < strataN; ++u) patch.stratigraphicUnits.push_back(patch.structural.strata[u]);

    const grid::TriangleSample tri = grid::locateTriangle(*grid, center);
    const double arcRad = std::min(std::numbers::pi, patch.radiusM / geometry::PlanetRadius);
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
            if (midInside || geometry::dot(fault.pA, center) >= cosRad || geometry::dot(fault.pB, center) >= cosRad)
                patch.nearbyFaults.push_back(fault);
        }
    }

    if (snap.riverCrossings) {
        collectPatchBoundaryRiverCrossings(*grid, *snap.riverCrossings, center, cosRad,
                                           patch.riverCrossings, &patch.totalRunoffM3Yr);
    }
    return patch;
}

} // namespace derivean::planet
