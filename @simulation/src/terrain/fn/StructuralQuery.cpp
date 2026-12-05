#include "terrain/fn/StructuralQuery.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "tectonics/fn/GeologicalMemory.hpp"
#include "tectonics/fn/StructuralFabric.hpp"
#include "terrain/fn/StratigraphicQuery.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace derivean::terrain {
namespace {

// Exact geodesic distance (m) from unit vector `u` on S^2 to the minor great-circle arc [pA, pB].
double arcDistanceM(geometry::Vec3 u, geometry::Vec3 pA, geometry::Vec3 pB) {
    const geometry::Vec3 nRaw = cross(pA, pB);
    const double nLenSq = dot(nRaw, nRaw);
    geometry::Vec3 closest = dot(u, pA) >= dot(u, pB) ? pA : pB;
    if (nLenSq > 1.0e-20) {
        const geometry::Vec3 nArc = nRaw * (1.0 / std::sqrt(nLenSq));
        const geometry::Vec3 proj = u - nArc * dot(u, nArc);
        const double projLenSq = dot(proj, proj);
        if (projLenSq > 1.0e-20) {
            const geometry::Vec3 tA = cross(nArc, pA);
            const geometry::Vec3 tB = cross(pB, nArc);
            if (dot(proj, tA) >= 0.0 && dot(proj, tB) >= 0.0)
                closest = proj * (1.0 / std::sqrt(projLenSq));
        }
    }
    const double sinAng = length(cross(u, closest));
    const double cosAng = std::clamp(dot(u, closest), -1.0, 1.0);
    return geometry::PlanetRadius * core::exact::atan2(sinAng, cosAng);
}

bool isStructuralEdge(const tectonics::EdgeKinematics& ek) {
    return ek.boundary != tectonics::BoundaryClass::None || ek.cumulativeThrowM != 0.0f
        || ek.cumulativeStrikeSlipM != 0.0f || ek.cumulativeThrustM != 0.0f
        || ek.cumulativeNormalM != 0.0f || ek.cumulativeStrikeSlipAbsM != 0.0f;
}

} // namespace

StructuralContract sampleStructuralContract(const TerrainContext& ctx, geometry::Vec3 unitDir,
                                            int32_t* cellHint) {
    const geometry::Vec3 u = normalized(unitDir);
    const grid::TriangleSample tri = grid::locateTriangleUnit(ctx.grid, u, cellHint ? *cellHint : -1);
    if (cellHint) *cellHint = tri.v[0];
    return sampleStructuralContract(ctx, tri, u);
}

StructuralContract sampleStructuralContract(const TerrainContext& ctx, const grid::TriangleSample& tri,
                                            geometry::Vec3 unitDir) {
    StructuralContract out{};
    const grid::IcoGrid& grid = ctx.grid;
    const geometry::Vec3 u = normalized(unitDir);
    if (ctx.ice) {
        if (ctx.ice->thicknessM.size() == std::size_t(grid.cells))
            out.iceThicknessM = grid::sampleField(ctx.ice->thicknessM, tri);
        if (ctx.ice->occupancyYears.size() == std::size_t(grid.cells))
            out.glacialOccupancyYears = grid::sampleField(ctx.ice->occupancyYears, tri);
        if (ctx.ice->fluxIntegralM2.size() == std::size_t(grid.cells))
            out.glacialFluxIntegralM2 = grid::sampleField(ctx.ice->fluxIntegralM2, tri);
        if (ctx.ice->flowFluxVecM2.size() == std::size_t(grid.cells)) {
            geometry::Vec3 qSum{};
            for (int k = 0; k < 3; ++k) {
                const geometry::Vec3 v = ctx.ice->flowFluxVecM2[std::size_t(tri.v[k])];
                if (tri.w[k] > 0.0 && dot(v, v) > 0.0)
                    qSum = qSum + tectonics::parallelTransportTangentS2(v, grid.centre[std::size_t(tri.v[k])], u) * tri.w[k];
            }
            const geometry::Vec3 qTan = qSum - u * dot(qSum, u);
            if (dot(qTan, qTan) > 1.0e-24) out.glacialFlowDirection = normalized(qTan);
        }
    }
    if (!ctx.structuralFabric) return out;
    const auto& fabric = *ctx.structuralFabric;
    const auto& cells = fabric.cells;
    const auto& edges = fabric.edges;
    if (cells.size() != std::size_t(grid.cells)) return out;
    const int domIdx = int(std::max_element(tri.w.begin(), tri.w.end()) - tri.w.begin());
    const std::size_t domCell = std::size_t(tri.v[domIdx]);

    tectonics::NematicTensor qSum{};
    std::array<double, tectonics::MaxStructuralFamilies> famWeights{};
    double cumThrust = 0.0, cumNormal = 0.0, cumStrike = 0.0;
    double curBurial = 0.0, peakBurial = 0.0, peakP = 0.0, peakT = 0.0;
    double exhum = 0.0, edifice = 0.0, retreat = 0.0, erodedTop = 0.0;
    double fCarb = 0.0, fClast = 0.0, fFlysch = 0.0, fRift = 0.0, fVolc = 0.0;
    for (int k = 0; k < 3; ++k) {
        const double w = tri.w[k];
        if (!(w > 0.0)) continue;
        const std::size_t vi = std::size_t(tri.v[k]);
        const auto& c = cells[vi];
        const auto qc = tectonics::nematicOuter(c.principalAxis, w * std::clamp(double(c.anisotropy), 0.0, 1.0));
        qSum.xx += qc.xx; qSum.yy += qc.yy; qSum.zz += qc.zz;
        qSum.xy += qc.xy; qSum.xz += qc.xz; qSum.yz += qc.yz;
        cumThrust += w * double(c.cumulativeThrustM); cumNormal += w * double(c.cumulativeNormalM);
        cumStrike += w * double(c.cumulativeStrikeSlipM);
        curBurial += w * double(c.currentBurialM); peakBurial += w * double(c.peakBurialM);
        peakP += w * double(c.peakPressurePa); peakT += w * double(c.peakTempK);
        exhum += w * double(c.cumulativeExhumationM); edifice += w * double(c.volcanicEdificeM);
        retreat += w * double(c.coastalRetreatM); erodedTop += w * double(c.erodedStrataTopM);
        fCarb += w * double(c.facies.marineCarbonate); fClast += w * double(c.facies.marineClastic);
        fFlysch += w * double(c.facies.forelandFlyschMolasse);
        fRift += w * double(c.facies.riftLacustrineEvaporite); fVolc += w * double(c.facies.volcanicEdifice);
        const uint8_t fc = std::min<uint8_t>(c.familyCount, uint8_t(tectonics::MaxStructuralFamilies));
        for (uint8_t fi = 0; fi < fc; ++fi) {
            auto fam = c.families[fi];
            fam.strikeAxis = tectonics::parallelTransportTangentS2(fam.strikeAxis, grid.centre[vi], u);
            tectonics::mergeWeightedFamilies(out.families, famWeights, out.familyCount,
                                             u, fam, w * std::clamp(double(fam.intensity), 0.0, 1.0));
        }
    }
    for (uint8_t fi = 0; fi < out.familyCount; ++fi)
        out.families[fi].intensity = float(std::clamp(famWeights[fi], 0.0, 1.0));
    tectonics::sortStructuralFamilies(out.families, out.familyCount);

    tectonics::decomposeTangentNematic(qSum, u, 1.0, out.principalAxis, out.anisotropy);
    out.cumulativeThrustM = float(cumThrust); out.cumulativeNormalM = float(cumNormal);
    out.cumulativeStrikeSlipM = float(cumStrike);
    out.currentBurialM = float(curBurial); out.peakBurialM = float(peakBurial);
    out.peakPressurePa = float(peakP); out.peakTempK = float(peakT);
    out.cumulativeExhumationM = float(exhum); out.volcanicEdificeM = float(edifice);
    out.coastalRetreatM = float(retreat); out.erodedStrataTopM = float(erodedTop);
    const double fSum = fCarb + fClast + fFlysch + fRift + fVolc;
    if (fSum > 0.0) {
        const double invF = 1.0 / fSum;
        out.facies = {
            float(fCarb * invF), float(fClast * invF), float(fFlysch * invF),
            float(fRift * invF), float(fVolc * invF),
        };
    }
    out.regime = cells[domCell].regime;
    out.boundary = cells[domCell].boundary;

    sampleStratigraphicStack(grid, cells, tri, domCell, tri.w[domIdx], u,
                             out.strata, out.strataCount, out.truncatedUnitId,
                             out.surfaceCompetence, out.maxCompetenceContrast);

    // 1. Search nearest material-advected fault (O(1) via CSR index, fallback scan if unindexed)
    //    and collect any static sourceEdges already owned by a live advected fault (prevents ghost duplicates).
    int32_t bestFaultIdx = -1;
    double bestFaultDist = std::numeric_limits<double>::infinity();
    // Physical lithospheric fault-zone search radius (independent of tectonic mesh spacing).
    constexpr double MaxFaultQueryRangeM = 250'000.0;
    std::array<int32_t, 32> ownedEdges{};
    int ownedEdgeCount = 0;
    if (!fabric.faults.empty()) {
        const bool hasIndex = fabric.faultCellOffsets.size() == std::size_t(grid.cells) + 1;
        const auto checkFault = [&](int32_t fi) {
            if (fi < 0 || std::size_t(fi) >= fabric.faults.size()) return;
            const auto& f = fabric.faults[std::size_t(fi)];
            if (f.sourceEdge >= 0 && ownedEdgeCount < int(ownedEdges.size())) {
                bool dup = false;
                for (int o = 0; o < ownedEdgeCount; ++o) if (ownedEdges[std::size_t(o)] == f.sourceEdge) { dup = true; break; }
                if (!dup) ownedEdges[std::size_t(ownedEdgeCount++)] = f.sourceEdge;
            }
            const double d = arcDistanceM(u, f.pA, f.pB);
            if (d <= MaxFaultQueryRangeM
                && (d < bestFaultDist || (d == bestFaultDist && (bestFaultIdx < 0 || f.id < fabric.faults[std::size_t(bestFaultIdx)].id)))) {
                bestFaultDist = d;
                bestFaultIdx = fi;
            }
        };
        if (hasIndex) {
            for (int k = 0; k < 3; ++k) {
                const std::size_t v = std::size_t(tri.v[k]);
                for (int32_t p = fabric.faultCellOffsets[v]; p < fabric.faultCellOffsets[v + 1]; ++p)
                    checkFault(fabric.faultCellIndices[std::size_t(p)]);
            }
        } else {
            for (std::size_t fi = 0; fi < fabric.faults.size(); ++fi) checkFault(int32_t(fi));
        }
    }

    // 2. Search local dual-edge kinematics around the containing primal triangle (<= 18 edges),
    //    skipping edges already represented by a material-advected fault.
    int32_t bestStructEdge = -1;
    double bestStructDist = std::numeric_limits<double>::infinity();
    if (edges.size() == grid.edges.size()) {
        std::array<int32_t, 18> cand{};
        int candCount = 0;
        for (int k = 0; k < 3; ++k) {
            const std::size_t v = std::size_t(tri.v[k]);
            const uint8_t deg = grid.degree[v];
            for (uint8_t s = 0; s < deg; ++s) {
                const int32_t e = grid.cellEdges[v][s];
                bool dup = false;
                for (int c = 0; c < candCount; ++c) if (cand[std::size_t(c)] == e) { dup = true; break; }
                if (!dup && candCount < int(cand.size())) cand[std::size_t(candCount++)] = e;
            }
        }
        for (int c = 0; c < candCount; ++c) {
            const int32_t e = cand[std::size_t(c)];
            if (!isStructuralEdge(edges[std::size_t(e)])) continue;
            bool ownedByFault = false;
            for (int o = 0; o < ownedEdgeCount; ++o) if (ownedEdges[std::size_t(o)] == e) { ownedByFault = true; break; }
            if (ownedByFault) continue;
            const auto& edge = grid.edges[std::size_t(e)];
            const double d = arcDistanceM(u, grid.triangles[std::size_t(edge.triA)].circumcentre,
                                          grid.triangles[std::size_t(edge.triB)].circumcentre);
            if (d < bestStructDist || (d == bestStructDist && e < bestStructEdge)) {
                bestStructDist = d;
                bestStructEdge = e;
            }
        }
    }

    if (bestFaultIdx >= 0 && bestFaultDist <= bestStructDist + 1.0) {
        const auto& f = fabric.faults[std::size_t(bestFaultIdx)];
        const geometry::Vec3 mid = normalized(f.pA + f.pB);
        const double side = dot(u - mid, f.hangNormal);
        const geometry::Vec3 strikeRaw = f.pB - f.pA;
        const geometry::Vec3 strikeMid = strikeRaw - mid * dot(strikeRaw, mid);
        const geometry::Vec3 strikeUnit = length(strikeMid) > 1.0e-12 ? normalized(strikeMid) : geometry::Vec3{};
        out.faultId = f.id;
        out.faultStrike = length(strikeUnit) > 0.5
            ? normalized(tectonics::parallelTransportTangentS2(strikeUnit, mid, u)) : geometry::Vec3{};
        out.faultDipRad = f.dipRad;
        out.faultActive = f.active;
        out.nearestEdge = f.sourceEdge;
        out.signedEdgeDistanceM = side >= 0.0 ? bestFaultDist : -bestFaultDist;
        out.edgeThrowM = f.cumulativeThrowM; out.edgeStrikeSlipM = f.cumulativeStrikeSlipM;
        out.edgeThrustM = f.cumulativeThrustM; out.edgeNormalM = f.cumulativeNormalM;
        out.edgeStrikeSlipAbsM = f.cumulativeStrikeSlipAbsM;
        if (f.boundary != tectonics::BoundaryClass::None) out.boundary = f.boundary;
    } else if (bestStructEdge >= 0) {
        const auto& edge = grid.edges[std::size_t(bestStructEdge)];
        const auto& ek = edges[std::size_t(bestStructEdge)];
        const double pol = ek.hangingWallSign < 0 ? -1.0 : 1.0;
        const double side = pol * dot(u, grid.centre[std::size_t(edge.left)] - grid.centre[std::size_t(edge.right)]);
        const geometry::Vec3 mid = normalized(grid.centre[std::size_t(edge.left)] + grid.centre[std::size_t(edge.right)]);
        out.nearestEdge = bestStructEdge;
        out.faultDipRad = tectonics::andersonDipForBoundary(ek.boundary);
        out.faultStrike = tectonics::parallelTransportTangentS2(normalized(cross(mid, edge.normal)), mid, u);
        out.signedEdgeDistanceM = side >= 0.0 ? bestStructDist : -bestStructDist;
        out.edgeThrowM = ek.cumulativeThrowM; out.edgeStrikeSlipM = ek.cumulativeStrikeSlipM;
        out.edgeThrustM = ek.cumulativeThrustM; out.edgeNormalM = ek.cumulativeNormalM;
        out.edgeStrikeSlipAbsM = ek.cumulativeStrikeSlipAbsM;
        if (ek.boundary != tectonics::BoundaryClass::None) out.boundary = ek.boundary;
    }
    return out;
}

} // namespace derivean::terrain
