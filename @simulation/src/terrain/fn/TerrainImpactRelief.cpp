#include "terrain/fn/TerrainInternal.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "geomorphology/fn/Landform.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "impacts/fn/Impacts.hpp"
#include "landform/fn/LandformCoastline.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/SedimentCompaction.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/CrustCut.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::terrain {
namespace {

enum class WaterRegime : uint8_t { NoWater, AllWet, AllDry, ShorelineCrossing };

struct FootprintWaterStatus {
    WaterRegime regime{WaterRegime::NoWater};
    double minMarginM{std::numeric_limits<double>::infinity()}; // min depth (AllWet) or min clearance (AllDry)
    double singleScale{1.0};
};

struct ImpactGuardScratch {
    std::vector<size_t> reaching;
    std::vector<impacts::CraterReliefBounds> bounds;
    std::vector<uint8_t> boundsReady, statusReady;
    std::vector<FootprintWaterStatus> status;
    std::vector<double> scales;
    std::vector<int32_t> bfsQueue;
    std::vector<uint32_t> visitMark;
    uint32_t visitStamp{0};
};

ImpactGuardScratch& guardScratch() { static thread_local ImpactGuardScratch tls; return tls; }
bool isActiveCrater(const impacts::ImpactCrater& c) { return c.freshness > 0.04 && c.radiusM > 10.0 && c.ejectaRadiusM > 10.0; }

double preCraterGroundAt(const TerrainContext& ctx, const grid::TriangleSample& tri,
                         geometry::Vec3 p, double filterMeters, int32_t coarseFace) {
    double ground = grid::sampleField(ctx.topography.elevation, tri);
    if (!ctx.landform) return ground;
    const double melt = grid::sampleField(ctx.crust.magmaShare, tri);
    const double lidM = ctx.lid.solidLid.empty() ? ctx.lithosphereM : grid::sampleField(ctx.lid.solidLid, tri);
    if (melt > 0.35 || (melt > 0.0 && lidM <= 0.0)) return ground;
    const grid::IcoGrid& grid = ctx.grid;
    const bool canEvalLoad = ctx.mantleTemp.size() == size_t(grid.cells)
                          && ctx.topography.elevation.size() == size_t(grid.cells);
    const bool hasBSed = !ctx.crust.basaltSediment.empty();
    double felsicM = 0.0, basaltM = 0.0, coverM = 0.0;
    for (int k = 0; k < 3; ++k) {
        if (tri.w[k] <= 0.0) continue;
        const size_t i = size_t(tri.v[k]);
        const double invA = 1.0 / grid.area[i], w = tri.w[k] * invA;
        felsicM += w * ctx.crust.felsic[i];
        const double basaltScale = (canEvalLoad && ctx.crust.basalt[i] > 0.0)
            ? (petrology::BasaltDensity / tectonics::columnLoadAt(ctx.columnLoadView(), i).basaltDensityKgM3) : 1.0;
        basaltM += w * ctx.crust.basalt[i] * basaltScale;
        if (!ctx.crust.alteredCrust.empty())
            basaltM += w * tectonics::granuliteVolume(ctx.crust.alteredCrust[i].granulite);
        coverM += tri.w[k] * petrology::compactSedimentColumn(
            ctx.crust.sediment[i] * invA, hasBSed ? ctx.crust.basaltSediment[i] * invA : 0.0, 0.0).compactedThicknessM;
    }
    const auto detail = geomorphology::sampleLandform(*ctx.landform, tri, p, filterMeters, coarseFace);
    return ground + std::max(-felsicM, double(detail.layers[0]))
                  + std::max(-basaltM, double(detail.layers[1]))
                  + std::max(-coverM, double(detail.layers[2]) + double(detail.layers[3]));
}

FootprintWaterStatus classifyCraterFootprint(const TerrainContext& ctx, const impacts::ImpactCrater& c,
                                             const impacts::CraterReliefBounds& bounds,
                                             double filterMeters, ImpactGuardScratch& sc) {
    FootprintWaterStatus out{};
    if (bounds.activeRadiusM <= 0.0 || (bounds.maxPositiveM <= 0.0 && bounds.maxNegativeM <= 0.0)) return out;

    const grid::IcoGrid& grid = ctx.grid;
    const geometry::Vec3 center = normalized(c.unitDir);
    bool hasWet = false, hasDry = false, hasWaterOnDry = false, hasWetHead = false, mixedHeads = false;
    double wetHead = ocean::DryWaterLevel;
    double minDepth = std::numeric_limits<double>::infinity();
    double minClearance = std::numeric_limits<double>::infinity();
    const auto isShoreline = [&]() { return mixedHeads || (hasWet && hasDry); };

    const auto samplePoint = [&](geometry::Vec3 p, int32_t& hint, int32_t& lastFace) {
        const grid::TriangleSample tri = grid::locateTriangleUnit(grid, p, hint, &lastFace, lastFace);
        hint = tri.v[0];
        const double z0 = preCraterGroundAt(ctx, tri, p, filterMeters, lastFace);
        const auto water = landform::evaluateMarineStillWater(ctx.ocean, ctx.hydrology, tri);
        const double head = water.wetShare > 0.5 ? water.stillLevel
            : (water.oceanConnected ? ctx.ocean.seaLevel : ocean::DryWaterLevel);
        if (head == ocean::DryWaterLevel) { hasDry = true; return; }
        if (z0 < head) {
            hasWet = true;
            if (!hasWetHead) { wetHead = head; hasWetHead = true; }
            else if (std::abs(head - wetHead) > 1e-6) { mixedHeads = true; }
            minDepth = std::min(minDepth, head - z0);
            return;
        }
        hasDry = true;
        hasWaterOnDry = true;
        minClearance = std::min(minClearance, z0 - head);
    };

    const int32_t centerCell = grid::locateCellUnit(grid, center);
    int32_t hint = centerCell, lastFace = -1;
    samplePoint(center, hint, lastFace);

    geometry::Vec3 e1{}, e2{};
    if (length(c.impactDirTangent) > 0.5) {
        const geometry::Vec3 t = c.impactDirTangent - center * dot(c.impactDirTangent, center);
        if (const double tLen = length(t); tLen > 1e-12) { e1 = t * (1.0 / tLen); e2 = cross(center, e1); }
    }
    if (length(e1) <= 0.5) {
        const auto frame = geometry::geographicFrame(center);
        e1 = frame.first; e2 = frame.second;
    }

    const double ell = std::clamp(c.ellipticity, 1.0, 2.4);
    const double radScale = c.excavatedOnGrid ? 1.0 : 3.1;
    const double aAct = std::min(radScale * c.radiusM * std::sqrt(ell), 0.99 * c.ejectaRadiusM);
    const double bAct = std::min(radScale * c.radiusM / std::sqrt(ell), 0.99 * c.ejectaRadiusM);

    // Outer 16-gon at 1.02 * active radius strictly circumscribes the ellipse (1/cos(pi/16) = 1.0196)
    // so piecewise-linear elevation extrema on any triangle cannot cross the water surface undetected.
    constexpr std::array<std::pair<double, int>, 3> Rings{{{0.35, 8}, {0.70, 12}, {1.02, 16}}};
    for (const auto& [frac, count] : Rings) {
        const double dTheta = (2.0 * std::numbers::pi) / double(count);
        for (int k = 0; k < count && !isShoreline(); ++k) {
            const double az = double(k) * dTheta;
            const double dx = frac * aAct * core::exact::cos(az);
            const double dy = frac * bAct * core::exact::sin(az);
            const double dist = std::sqrt(dx * dx + dy * dy);
            if (dist <= 1e-9) continue;
            const double arc = std::min(std::numbers::pi - 1e-6, dist / geometry::PlanetRadius);
            const geometry::Vec3 tang = (e1 * dx + e2 * dy) * (1.0 / dist);
            samplePoint(normalized(center * core::exact::cos(arc) + tang * core::exact::sin(arc)), hint, lastFace);
        }
    }

    // Visit any macro grid vertices enclosed by the active footprint (purely geometric, O(1) when sub-cell).
    if (!isShoreline()) {
        const double cosAct = core::exact::cos(std::min(std::numbers::pi, (bounds.activeRadiusM * 1.02) / geometry::PlanetRadius));
        bool anyNbInside = false;
        for (int32_t nb : grid.neighbors[size_t(centerCell)])
            if (nb >= 0 && dot(grid.centre[size_t(nb)], center) >= cosAct) { anyNbInside = true; break; }
        if (anyNbInside) {
            if (sc.visitMark.size() != size_t(grid.cells)) sc.visitMark.assign(size_t(grid.cells), 0);
            if (++sc.visitStamp == 0) { std::fill(sc.visitMark.begin(), sc.visitMark.end(), 0); sc.visitStamp = 1; }
            sc.bfsQueue.assign(1, centerCell);
            sc.visitMark[size_t(centerCell)] = sc.visitStamp;
            for (size_t qh = 0; qh < sc.bfsQueue.size() && !isShoreline(); ++qh) {
                for (int32_t nb : grid.neighbors[size_t(sc.bfsQueue[qh])]) {
                    if (nb < 0 || sc.visitMark[size_t(nb)] == sc.visitStamp || dot(grid.centre[size_t(nb)], center) < cosAct) continue;
                    sc.visitMark[size_t(nb)] = sc.visitStamp;
                    sc.bfsQueue.push_back(nb);
                    int32_t vHint = nb, vFace = -1;
                    samplePoint(grid.centre[size_t(nb)], vHint, vFace);
                    if (isShoreline()) break;
                }
            }
        }
    }

    if (isShoreline()) { out.regime = WaterRegime::ShorelineCrossing; out.singleScale = 0.0; }
    else if (hasWet) {
        out.regime = WaterRegime::AllWet; out.minMarginM = minDepth;
        out.singleScale = bounds.maxPositiveM > 0.0 ? std::clamp(minDepth / bounds.maxPositiveM, 0.0, 1.0) : 1.0;
    } else if (hasWaterOnDry) {
        out.regime = WaterRegime::AllDry; out.minMarginM = minClearance;
        out.singleScale = bounds.maxNegativeM > 0.0 ? std::clamp(minClearance / bounds.maxNegativeM, 0.0, 1.0) : 1.0;
    }
    return out;
}

bool footprintsOverlap(const impacts::ImpactCrater& a, double radA, const impacts::ImpactCrater& b, double radB) {
    if (radA <= 0.0 || radB <= 0.0) return false;
    const double sumR = radA + radB;
    return sumR >= std::numbers::pi * geometry::PlanetRadius
        || dot(normalized(a.unitDir), normalized(b.unitDir)) >= core::exact::cos(sumR / geometry::PlanetRadius);
}

} // namespace

void applyImpactRelief(const TerrainContext& ctx, geometry::Vec3 u, int32_t,
                       double filterMeters, TerrainColumn& column, geometry::Vec3& gradient,
                       TerrainBreakdown* breakdown) {
    const auto& craters = ctx.impacts.craters;
    if (craters.empty()) return;
    auto& sc = guardScratch();
    sc.reaching.clear();
    const size_t n = craters.size();
    for (size_t i = 0; i < n; ++i)
        if (isActiveCrater(craters[i]) && dot(u, craters[i].unitDir) >= craters[i].cosReach) sc.reaching.push_back(i);
    if (sc.reaching.empty()) return;

    const bool hasAnyWater = (ctx.ocean.surfaceWater > 0.0 && ctx.ocean.seaLevel != ocean::DryWaterLevel)
        || !ctx.ocean.marinePoolLevel.empty() || !ctx.hydrology.freshwaterLevel.empty();
    std::span<const double> scaleSpan{};
    if (hasAnyWater) {
        sc.bounds.resize(n); sc.boundsReady.assign(n, 0);
        sc.status.resize(n); sc.statusReady.assign(n, 0);
        sc.scales.assign(n, 1.0);
        const auto getBounds = [&](size_t idx) -> const impacts::CraterReliefBounds& {
            if (!sc.boundsReady[idx]) { sc.bounds[idx] = impacts::craterReliefBounds(craters[idx]); sc.boundsReady[idx] = 1; }
            return sc.bounds[idx];
        };
        const auto getStatus = [&](size_t idx) -> const FootprintWaterStatus& {
            if (!sc.statusReady[idx]) { sc.status[idx] = classifyCraterFootprint(ctx, craters[idx], getBounds(idx), filterMeters, sc); sc.statusReady[idx] = 1; }
            return sc.status[idx];
        };
        // Enforce water-volume conservation on the final composed terrain for both resolved
        // (`excavatedOnGrid`) and unresolved craters via a spatially constant per-crater scale.
        for (size_t i : sc.reaching) {
            const auto& bi = getBounds(i);
            const auto& si = getStatus(i);
            if (si.regime == WaterRegime::ShorelineCrossing) { sc.scales[i] = 0.0; continue; }
            if (si.regime == WaterRegime::NoWater || si.singleScale <= 0.0) { sc.scales[i] = si.singleScale; continue; }
            const bool wet = (si.regime == WaterRegime::AllWet);
            const auto ampOf = [wet](const impacts::CraterReliefBounds& b) { return wet ? b.maxPositiveM : b.maxNegativeM; };
            double budgetSum = si.singleScale * ampOf(bi);
            for (size_t j = 0; j < n; ++j) {
                if (j == i || !isActiveCrater(craters[j])) continue;
                if (!footprintsOverlap(craters[i], bi.activeRadiusM, craters[j], craters[j].ejectaRadiusM)) continue;
                const auto& bj = getBounds(j);
                if (!footprintsOverlap(craters[i], bi.activeRadiusM, craters[j], bj.activeRadiusM)) continue;
                if (const auto& sj = getStatus(j); sj.regime == si.regime) budgetSum += sj.singleScale * ampOf(bj);
            }
            sc.scales[i] = budgetSum > 0.0 ? si.singleScale * std::min(1.0, si.minMarginM / budgetSum) : si.singleScale;
        }
        scaleSpan = sc.scales;
    }
    const impacts::ImpactRelief impact = impacts::evaluateImpactRelief(craters, u, filterMeters, ctx.time, scaleSpan);
    if (impact.offset != 0.0 || impact.residualHeatK > 0.0) {
        column.ground += impact.offset; gradient = gradient + impact.grad; column.impactHeatK = impact.residualHeatK;
        if (breakdown) breakdown->impactOffsetM = impact.offset;
    }
}

} // namespace derivean::terrain
