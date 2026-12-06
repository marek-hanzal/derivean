#include "terrain/fn/TerrainImpactInternal.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "geomorphology/fn/Landform.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "landform/fn/LandformCoastline.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/SedimentCompaction.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/CrustCut.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::terrain {
namespace {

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

} // namespace

FootprintWaterStatus classifyCraterFootprint(const TerrainContext& ctx, const impacts::ImpactCrater& c,
                                             const impacts::CraterReliefBounds& bounds,
                                             double filterMeters, ImpactFootprintScratch& sc,
                                             std::vector<int32_t>& outTouchedCells) {
    FootprintWaterStatus out{};
    outTouchedCells.clear();
    if (bounds.activeRadiusM <= 0.0 || (bounds.maxPositiveM <= 0.0 && bounds.maxNegativeM <= 0.0)) return out;

    const grid::IcoGrid& grid = ctx.grid;
    if (sc.touchMark.size() != size_t(grid.cells)) sc.touchMark.assign(size_t(grid.cells), 0);
    if (++sc.touchStamp == 0) { std::fill(sc.touchMark.begin(), sc.touchMark.end(), 0); sc.touchStamp = 1; }

    const geometry::Vec3 center = normalized(c.unitDir);
    bool hasWet = false, hasDry = false, hasWaterOnDry = false, hasWetHead = false, mixedHeads = false;
    double wetHead = ocean::DryWaterLevel;
    double minDepth = std::numeric_limits<double>::infinity();
    double minClearance = std::numeric_limits<double>::infinity();
    const auto isShoreline = [&]() { return mixedHeads || (hasWet && hasDry); };

    const auto samplePoint = [&](geometry::Vec3 p, int32_t& hint, int32_t& lastFace) {
        const grid::TriangleSample tri = grid::locateTriangleUnit(grid, p, hint, &lastFace, lastFace);
        hint = tri.v[0];
        for (int k = 0; k < 3; ++k) {
            const int32_t v = tri.v[size_t(k)];
            if (v >= 0 && sc.touchMark[size_t(v)] != sc.touchStamp) {
                sc.touchMark[size_t(v)] = sc.touchStamp;
                outTouchedCells.push_back(v);
            }
        }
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

} // namespace derivean::terrain
