#include "tectonics/fn/GeologicalMemory.hpp"

#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace derivean::tectonics {
namespace {

constexpr std::size_t MaxAdvectedFaults = 8192;

geometry::Vec3 projectUnitTangent(geometry::Vec3 v, geometry::Vec3 normal) {
    const geometry::Vec3 t = v - normal * dot(v, normal);
    const double len = length(t);
    return len > 1.0e-12 ? t * (1.0 / len) : geometry::Vec3{};
}

geometry::Vec3 velocityAt(const grid::IcoGrid& grid, std::span<const geometry::Vec3> vel,
                          geometry::Vec3 point, int32_t& hint) {
    const auto tri = grid::locateTriangleUnit(grid, point, hint);
    hint = tri.v[0];
    geometry::Vec3 v{};
    for (std::size_t k = 0; k < 3; ++k) v = v + vel[std::size_t(tri.v[k])] * tri.w[k];
    return v - point * dot(point, v);
}

geometry::Vec3 faultRotationRate(const grid::IcoGrid& grid, std::span<const geometry::Vec3> vel,
                                 const AdvectedFault& fault, int32_t& hint) {
    const geometry::Vec3 center = normalized(fault.pA + fault.pB);
    const geometry::Vec3 translation = cross(center, velocityAt(grid, vel, center, hint)) * (1.0 / geometry::PlanetRadius);
    double spin = 0.0, support = 0.0;
    for (const geometry::Vec3 pt : {fault.pA, fault.pB}) {
        const geometry::Vec3 tangent = cross(center, pt);
        const geometry::Vec3 residual = velocityAt(grid, vel, pt, hint) * (1.0 / geometry::PlanetRadius) - cross(translation, pt);
        spin += dot(tangent, residual);
        support += dot(tangent, tangent);
    }
    return support > 0.0 ? translation + center * (spin / support) : translation;
}

geometry::Vec3 rodriguesRotate(geometry::Vec3 v, geometry::Vec3 axis, double cosine, double sine) {
    return v * cosine + cross(axis, v) * sine + axis * (dot(axis, v) * (1.0 - cosine));
}

void rotateFault(AdvectedFault& fault, geometry::Vec3 rate, double years) {
    const double speed = length(rate);
    if (!(speed > 0.0) || !(years > 0.0)) return;
    const geometry::Vec3 axis = rate * (1.0 / speed);
    const double cosine = core::exact::cos(speed * years), sine = core::exact::sin(speed * years);
    fault.pA = normalized(rodriguesRotate(fault.pA, axis, cosine, sine));
    fault.pB = normalized(rodriguesRotate(fault.pB, axis, cosine, sine));
    const geometry::Vec3 mid = normalized(fault.pA + fault.pB);
    const geometry::Vec3 rotNorm = rodriguesRotate(fault.hangNormal, axis, cosine, sine);
    const geometry::Vec3 strike = projectUnitTangent(fault.pB - fault.pA, mid);
    geometry::Vec3 ortho = rotNorm - mid * dot(rotNorm, mid);
    if (length(strike) > 0.5) ortho = ortho - strike * dot(ortho, strike);
    if (const double len = length(ortho); len > 1.0e-12) {
        fault.hangNormal = ortho * (1.0 / len);
    } else if (length(strike) > 0.5) {
        const geometry::Vec3 fallback = normalized(cross(mid, strike));
        fault.hangNormal = dot(fallback, rotNorm) >= 0.0 ? fallback : -fallback;
    }
}

bool isStructuralEdge(const EdgeKinematics& ek) {
    return ek.boundary != BoundaryClass::None || ek.cumulativeThrowM != 0.0f || ek.cumulativeStrikeSlipM != 0.0f
        || ek.cumulativeThrustM != 0.0f || ek.cumulativeNormalM != 0.0f || ek.cumulativeStrikeSlipAbsM != 0.0f;
}
int32_t faultSeedHint(const grid::IcoGrid& grid, const AdvectedFault& f) {
    return (f.sourceEdge >= 0 && std::size_t(f.sourceEdge) < grid.edges.size())
        ? grid.edges[std::size_t(f.sourceEdge)].left : -1;
}

} // namespace

void rebuildFaultIndex(const grid::IcoGrid& grid, StructuralFabric& fabric, core::Workers* workers) {
    const std::size_t nCells = std::size_t(grid.cells), nFaults = fabric.faults.size();
    fabric.faultCellOffsets.assign(nCells + 1, 0);
    fabric.faultCellIndices.clear();
    if (nFaults == 0 || nCells == 0) return;

    struct FaultCells { std::array<int32_t, 24> cells{}; uint8_t count{}; };
    static thread_local std::vector<FaultCells> perFault;
    perFault.resize(nFaults);
    FaultCells* perFaultPtr = perFault.data();
    const auto locateRange = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const auto& f = fabric.faults[std::size_t(i)];
            const geometry::Vec3 mid = normalized(f.pA + f.pB);
            auto& out = perFaultPtr[std::size_t(i)];
            uint8_t localCount = 0;
            const auto addCell = [&](int32_t c) {
                if (c < 0 || std::size_t(c) >= nCells) return;
                for (uint8_t k = 0; k < localCount; ++k) if (out.cells[k] == c) return;
                if (localCount < out.cells.size()) out.cells[localCount++] = c;
            };
            int32_t hint = faultSeedHint(grid, f);
            for (const geometry::Vec3 pt : {f.pA, mid, f.pB}) {
                const int32_t c = grid::locateCellUnit(grid, pt, hint);
                hint = c;
                addCell(c);
                for (uint8_t k = 0; k < grid.degree[std::size_t(c)]; ++k) addCell(grid.neighbors[std::size_t(c)][k]);
            }
            out.count = localCount;
        }
    };
    if (workers && nFaults >= 256) workers->parallelFor(int(nFaults), locateRange, 128);
    else locateRange(0, int(nFaults));

    std::size_t totalEntries = 0;
    for (std::size_t fi = 0; fi < nFaults; ++fi) {
        const auto& fc = perFault[fi];
        totalEntries += fc.count;
        for (uint8_t k = 0; k < fc.count; ++k) ++fabric.faultCellOffsets[std::size_t(fc.cells[k]) + 1];
    }
    for (std::size_t c = 0; c < nCells; ++c) fabric.faultCellOffsets[c + 1] += fabric.faultCellOffsets[c];
    fabric.faultCellIndices.assign(totalEntries, -1);
    std::vector<int32_t> writePos(fabric.faultCellOffsets.begin(), fabric.faultCellOffsets.end() - 1);
    for (std::size_t fi = 0; fi < nFaults; ++fi)
        for (uint8_t k = 0; k < perFault[fi].count; ++k)
            fabric.faultCellIndices[std::size_t(writePos[std::size_t(perFault[fi].cells[k])]++)] = int32_t(fi);
}

void syncAdvectedFaultsFromEdges(const TectonicsContext& ctx, double /*dtYears*/,
                                 std::span<const uint8_t> edgeActiveMask, core::Workers* workers) {
    if (!ctx.grid) return;
    const grid::IcoGrid& grid = *ctx.grid;
    auto& fabric = ctx.tectonics.fabric;
    const std::size_t nCells = std::size_t(grid.cells), nEdges = grid.edges.size();
    if (fabric.edges.size() != nEdges) return;

    const std::size_t nOldFaults = fabric.faults.size();
    std::vector<uint8_t> eraseFault(nOldFaults, 0);
    const auto checkAlive = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            auto& f = fabric.faults[std::size_t(i)];
            f.active = false;
            const int32_t c = grid::locateCellUnit(grid, normalized(f.pA + f.pB), faultSeedHint(grid, f));
            const double magma = ctx.crust.magmaShare.size() == nCells ? double(ctx.crust.magmaShare[std::size_t(c)]) : 0.0;
            if (lithosphereDepthAt(ctx.lid, ctx.lithosphereM, std::size_t(c)) <= 0.0 || magma >= 1.0)
                eraseFault[std::size_t(i)] = 1;
        }
    };
    if (workers && nOldFaults >= 256) workers->parallelFor(int(nOldFaults), checkAlive, 128);
    else checkAlive(0, int(nOldFaults));
    std::size_t keep = 0;
    for (std::size_t i = 0; i < nOldFaults; ++i)
        if (!eraseFault[i]) { if (keep != i) fabric.faults[keep] = fabric.faults[i]; ++keep; }
    fabric.faults.resize(keep);

    std::vector<int32_t> faultBySourceEdge(nEdges, -1);
    for (std::size_t fi = 0; fi < fabric.faults.size(); ++fi) {
        const int32_t se = fabric.faults[fi].sourceEdge;
        if (se >= 0 && std::size_t(se) < nEdges) faultBySourceEdge[std::size_t(se)] = int32_t(fi);
    }

    for (std::size_t e = 0; e < nEdges; ++e) {
        const auto& ek = fabric.edges[e];
        if (!isStructuralEdge(ek)) continue;
        const bool isActive = e < edgeActiveMask.size() && edgeActiveMask[e] != 0;
        const auto& edge = grid.edges[e];
        const geometry::Vec3 pA = grid.triangles[std::size_t(edge.triA)].circumcentre;
        const geometry::Vec3 pB = grid.triangles[std::size_t(edge.triB)].circumcentre;
        const geometry::Vec3 mid = normalized(pA + pB);
        const double pol = ek.hangingWallSign < 0 ? -1.0 : 1.0;
        const geometry::Vec3 hangRaw = projectUnitTangent((grid.centre[std::size_t(edge.left)] - grid.centre[std::size_t(edge.right)]) * pol, mid);
        const geometry::Vec3 hangNormal = length(hangRaw) > 0.5 ? hangRaw : projectUnitTangent(-edge.normal * pol, mid);
        if (const int32_t existing = faultBySourceEdge[e]; existing >= 0) {
            auto& f = fabric.faults[std::size_t(existing)];
            f.cumulativeThrowM = ek.cumulativeThrowM; f.cumulativeStrikeSlipM = ek.cumulativeStrikeSlipM;
            f.cumulativeThrustM = ek.cumulativeThrustM; f.cumulativeNormalM = ek.cumulativeNormalM; f.cumulativeStrikeSlipAbsM = ek.cumulativeStrikeSlipAbsM;
            f.boundary = ek.boundary; f.dipRad = andersonDipForBoundary(ek.boundary); f.active = isActive;
            if (isActive) { f.pA = pA; f.pB = pB; if (length(hangNormal) > 0.5) f.hangNormal = hangNormal; }
            continue;
        }
        const bool hasSlip = ek.cumulativeThrowM != 0.0f || ek.cumulativeStrikeSlipM != 0.0f
            || ek.cumulativeThrustM != 0.0f || ek.cumulativeNormalM != 0.0f || ek.cumulativeStrikeSlipAbsM != 0.0f;
        if (!isActive && !hasSlip) continue;
        faultBySourceEdge[e] = int32_t(fabric.faults.size());
        fabric.faults.push_back({fabric.nextFaultId++, pA, pB, hangNormal, ek.cumulativeThrowM, ek.cumulativeStrikeSlipM,
            ek.cumulativeThrustM, ek.cumulativeNormalM, ek.cumulativeStrikeSlipAbsM,
            andersonDipForBoundary(ek.boundary), float(ctx.ageYears), int32_t(e), ek.boundary, isActive});
    }
    if (fabric.faults.size() > MaxAdvectedFaults) {
        const auto faultSlip = [](const AdvectedFault& f) {
            return std::max(std::abs(double(f.cumulativeThrowM)), double(f.cumulativeThrustM) + double(f.cumulativeNormalM))
                 + std::max(std::abs(double(f.cumulativeStrikeSlipM)), double(f.cumulativeStrikeSlipAbsM));
        };
        std::sort(fabric.faults.begin(), fabric.faults.end(), [&](const AdvectedFault& a, const AdvectedFault& b) {
            if (a.active != b.active) return a.active > b.active;
            const double dA = faultSlip(a), dB = faultSlip(b);
            return dA != dB ? dA > dB : a.id < b.id;
        });
        fabric.faults.resize(MaxAdvectedFaults);
        std::sort(fabric.faults.begin(), fabric.faults.end(), [](const AdvectedFault& a, const AdvectedFault& b) { return a.id < b.id; });
    }
    rebuildFaultIndex(grid, fabric, workers);
}

void advectFaults(const CrustTransportContext& ctx, double dtYears, core::Workers* workers, bool rebuildIndex) {
    if (!ctx.grid || !(dtYears > 0.0) || ctx.lid.velocity.empty()) return;
    auto& fabric = ctx.tectonics.fabric;
    if (fabric.faults.empty()) return;
    const grid::IcoGrid& grid = *ctx.grid;
    const std::size_t nFaults = fabric.faults.size(), nEdges = grid.edges.size();
    std::vector<int32_t> detached(nFaults, -1);

    double maxSpeed = 0.0;
    for (const auto& v : ctx.lid.velocity) maxSpeed = std::max(maxSpeed, length(v));
    const int substeps = (maxSpeed > 0.0 && grid.meanSpacing > 0.0)
        ? std::clamp(int(std::ceil(maxSpeed * dtYears / (0.5 * grid.meanSpacing))), 1, 32) : 1;
    const double subDt = dtYears / double(substeps);
    const auto stepRange = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            auto& f = fabric.faults[std::size_t(i)];
            int32_t hint = faultSeedHint(grid, f);
            for (int s = 0; maxSpeed > 0.0 && s < substeps; ++s) {
                AdvectedFault midFault = f;
                rotateFault(midFault, faultRotationRate(grid, ctx.lid.velocity, f, hint), 0.5 * subDt);
                rotateFault(f, faultRotationRate(grid, ctx.lid.velocity, midFault, hint), subDt);
            }
            if (f.sourceEdge >= 0 && std::size_t(f.sourceEdge) < nEdges) {
                const auto& oe = grid.edges[std::size_t(f.sourceEdge)];
                const geometry::Vec3 origMid = normalized(grid.triangles[std::size_t(oe.triA)].circumcentre
                                                          + grid.triangles[std::size_t(oe.triB)].circumcentre);
                if (length(normalized(f.pA + f.pB) - origMid) * geometry::PlanetRadius > 0.15 * oe.length) {
                    detached[std::size_t(i)] = f.sourceEdge; f.sourceEdge = -1; f.active = false;
                }
            }
        }
    };
    if (workers && int(nFaults) >= 256) workers->parallelFor(int(nFaults), stepRange, 128);
    else stepRange(0, int(nFaults));
    for (const int32_t oldEdge : detached)
        if (oldEdge >= 0 && std::size_t(oldEdge) < fabric.edges.size()) fabric.edges[std::size_t(oldEdge)] = {};
    if (rebuildIndex) rebuildFaultIndex(grid, fabric, workers);
}

} // namespace derivean::tectonics
