#include "impacts/fn/Impacts.hpp"
#include "impacts/fn/ImpactInternal.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Water.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/CrustCut.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>
#include <vector>

namespace derivean::impacts {

bool applyCratersToPlanet(ImpactContext& ctx) {
    if (!ctx.grid || ctx.impacts.craters.empty()) return false;
    const grid::IcoGrid& grid = *ctx.grid;
    const size_t n = size_t(grid.cells);
    if (ctx.crust.felsic.size() != n || ctx.crust.basalt.size() != n || ctx.crust.sediment.size() != n) return false;
    if (ctx.crust.basaltSediment.size() != n) ctx.crust.basaltSediment.assign(n, 0.0);
    bool excavatedAny = false;

    struct ImpactExcavationWorkspace {
        std::vector<std::pair<size_t, double>> cavity, collar;
        std::vector<int32_t> queue;
        std::vector<uint32_t> stamp;
        uint32_t epoch{0};
    };
    static thread_local ImpactExcavationWorkspace ws;
    if (ws.stamp.size() != n) {
        ws.stamp.assign(n, 0);
        ws.epoch = 0;
    }

    for (ImpactCrater& c : ctx.impacts.craters) {
        if (c.excavationAttempted || c.excavatedOnGrid) continue;
        c.excavationAttempted = true;
        // Fixed SI physical minimum radius for macro-grid crustal excavation (Melosh 1989); smaller
        // craters remain purely analytic sub-grid relief without depending on grid.meanSpacing.
        constexpr double MinMacroExcavationRadiusM = 25'000.0;
        if (c.radiusM < MinMacroExcavationRadiusM || c.freshness < 0.12) continue;

        const double R = c.radiusM, ell = std::clamp(c.ellipticity, 1.0, 2.4);
        const double aSemi = R * std::sqrt(ell), bSemi = R / std::sqrt(ell);
        const double outerR = std::min({c.ejectaRadiusM, 2.6 * aSemi, std::numbers::pi * geometry::PlanetRadius});
        const double cosOuter = core::exact::cos(std::min(std::numbers::pi, outerR / geometry::PlanetRadius));
        const int32_t seedCell = grid::locateCell(grid, c.unitDir);
        const auto envCenter = impactEnvironment(ctx.view(), size_t(seedCell));
        // Scale transient cavity depth by Airy rebound 1/(1 - rho_c/rho_m) so post-rebound basins match c.depthM.
        const double airyFactor = 1.0 / (1.0 - std::clamp(envCenter.rockDensityKgM3 / petrology::MantleDensity, 0.5, 0.92));
        const double maxExcDepth = std::min({c.depthM * airyFactor * c.freshness, 0.28 * (2.0 * R), 25'000.0});
        const geometry::Vec3 fwd = length(c.impactDirTangent) > 0.5 ? projectTangent(c.impactDirTangent, c.unitDir) : geometry::Vec3{};
        const geometry::Vec3 side = length(fwd) > 0.5 ? cross(c.unitDir, fwd) : geometry::Vec3{};
        const double obliq = smooth01(35.0, 10.0, c.impactAngleDeg);
        // Exact analytic paraboloid cavity integral (Melosh 1989): 0.5 * pi * (0.88 * R)^2.
        const double physicalBowlArea = 0.5 * std::numbers::pi * (0.88 * R) * (0.88 * R);
        const auto evalRhoAz = [&](size_t idx, double& outR) -> std::pair<double, double> {
            const double cd = dot(grid.centre[idx], c.unitDir);
            const double r = core::exact::acos(std::clamp(cd, -1.0, 1.0)) * geometry::PlanetRadius;
            outR = r;
            double rho = r / R, azimuthW = 1.0;
            if (length(fwd) > 0.5 && r > 1.0) {
                const geometry::Vec3 radDir = projectTangent(grid.centre[idx] - c.unitDir * cd, c.unitDir);
                const double cosPhi = std::clamp(dot(radDir, fwd), -1.0, 1.0);
                const double sinPhi = std::clamp(dot(radDir, side), -1.0, 1.0);
                const double xPar = r * cosPhi, xPerp = r * sinPhi;
                rho = std::sqrt((xPar / aSemi) * (xPar / aSemi) + (xPerp / bSemi) * (xPerp / bSemi));
                azimuthW = std::max(0.15, 1.0 + obliq * (0.45 * (sinPhi * sinPhi - 0.5) + 0.35 * cosPhi
                                                         - 0.55 * smooth01(-0.35, -0.95, cosPhi)));
            }
            return {rho, azimuthW};
        };

        ws.cavity.clear();
        ws.collar.clear();
        ws.queue.clear();
        if (++ws.epoch == 0) { ws.stamp.assign(n, 0); ws.epoch = 1; }
        double cavityWeightSum = 0.0, collarWeightSum = 0.0;
        ws.stamp[size_t(seedCell)] = ws.epoch;
        ws.queue.push_back(seedCell);
        for (size_t head = 0; head < ws.queue.size(); ++head) {
            const size_t i = size_t(ws.queue[head]);
            const double cd = dot(grid.centre[i], c.unitDir);
            if (cd < cosOuter && head > 0) continue;
            const uint8_t deg = grid.degree[i];
            for (uint8_t k = 0; k < deg; ++k) {
                const int32_t nb = grid.neighbors[i][k];
                if (ws.stamp[size_t(nb)] == ws.epoch) continue;
                if (dot(grid.centre[size_t(nb)], c.unitDir) >= cosOuter) {
                    ws.stamp[size_t(nb)] = ws.epoch;
                    ws.queue.push_back(nb);
                }
            }
            if (cd < cosOuter) continue;
            double r = 0.0;
            const auto [rho, azimuthW] = evalRhoAz(i, r);
            if (rho < 0.88) {
                const double w = (1.0 - (rho / 0.88) * (rho / 0.88)) * grid.area[i];
                ws.cavity.emplace_back(i, w);
                cavityWeightSum += w;
            } else if (r <= outerR) {
                const double w = grid.area[i] * azimuthW / core::exact::pow(std::max(0.90, rho), 3.0);
                ws.collar.emplace_back(i, w);
                collarWeightSum += w;
            }
        }
        // Sub-cell cavity conservation: if the crater sits on a Voronoi edge/vertex or R is smaller
        // than cell spacing, distribute the exact physical cavity integral across the enclosing triangle,
        // and strip those cavity vertices from ws.collar so ejecta never dumps back into the cavity.
        if (ws.cavity.empty() || !(cavityWeightSum > 0.0)) {
            const grid::TriangleSample tri = grid::locateTriangle(grid, c.unitDir, seedCell);
            if (++ws.epoch == 0) { ws.stamp.assign(n, 0); ws.epoch = 1; }
            for (int k = 0; k < 3; ++k) {
                if (tri.w[size_t(k)] > 0.0) {
                    const size_t vi = size_t(tri.v[size_t(k)]);
                    ws.cavity.emplace_back(vi, tri.w[size_t(k)]);
                    ws.stamp[vi] = ws.epoch;
                    cavityWeightSum += tri.w[size_t(k)];
                }
            }
            if (!ws.collar.empty()) {
                collarWeightSum = 0.0;
                size_t keep = 0;
                for (size_t idx = 0; idx < ws.collar.size(); ++idx) {
                    if (ws.stamp[ws.collar[idx].first] == ws.epoch) continue;
                    ws.collar[keep++] = ws.collar[idx];
                    collarWeightSum += ws.collar[idx].second;
                }
                ws.collar.resize(keep);
            }
        }
        // Sub-cell ejecta collar conservation: if outerR falls inside 1 cell, deposit conservatively
        // onto the immediate surrounding 1-ring of the cavity footprint (Housen et al. 1983).
        if (collarWeightSum <= 0.0 && !ws.cavity.empty()) {
            if (++ws.epoch == 0) { ws.stamp.assign(n, 0); ws.epoch = 1; }
            for (const auto& [ci, _] : ws.cavity) ws.stamp[ci] = ws.epoch;
            for (const auto& [ci, _] : ws.cavity) {
                const uint8_t deg = grid.degree[ci];
                for (uint8_t k = 0; k < deg; ++k) {
                    const size_t nb = size_t(grid.neighbors[ci][k]);
                    if (ws.stamp[nb] == ws.epoch) continue;
                    ws.stamp[nb] = ws.epoch;
                    double r = 0.0;
                    const auto [rho, azimuthW] = evalRhoAz(nb, r);
                    const double w = grid.area[nb] * azimuthW / core::exact::pow(std::max(0.90, rho), 3.0);
                    ws.collar.emplace_back(nb, w);
                    collarWeightSum += w;
                }
            }
        }

        if (collarWeightSum <= 0.0 || cavityWeightSum <= 0.0 || ws.cavity.empty()) continue;

        double totalFelsicExc = 0.0, totalBasaltExc = 0.0, totalMeltMoved = 0.0, releasedWater = 0.0;
        const bool emplaceMelt = c.meltThicknessM > 0.0 && c.energyJoules > 0.0;
        if (emplaceMelt && ctx.crust.magmaticCrust.size() != n) ctx.crust.magmaticCrust.resize(n);
        const bool damageLithosphere = c.energyJoules >= 1.0e22 && ctx.tectonics.damage.size() == n;
        const double impactDamageScale = damageLithosphere
            ? (0.25 + 0.75 * std::clamp((core::exact::log10(c.energyJoules) - 22.0) / 2.0, 0.0, 1.0)) : 0.0;
        const bool hasMantleTemp = ctx.mantleTemp.size() == n;
        const double invCavityWeight = 1.0 / cavityWeightSum;
        for (const auto& [i, cavWeight] : ws.cavity) {
            const double effArea = physicalBowlArea * (cavWeight * invCavityWeight);
            const double bowlFrac = std::clamp(effArea / std::max(1.0, grid.area[i]), 0.0, 1.0);
            double rockVolume = maxExcDepth * effArea;
            if (!ctx.crust.magmaticCrust.empty()) {
                const auto& magma = ctx.crust.magmaticCrust[i];
                rockVolume = std::max(0.0, rockVolume - magma.lava.volume);
                if (magma.intrusion.volume + magma.felsic.volume > 0.0)
                    rockVolume = std::min(rockVolume, tectonics::sedimentVolume(ctx.crust, i) + ctx.crust.felsic[i] + ctx.crust.basalt[i]);
            }
            const auto cut = tectonics::cutSurface(ctx.crust, ctx.grid->area, i, rockVolume);
            double ejectFelsic = cut.felsic, ejectBasalt = cut.basalt;
            if (emplaceMelt && (ejectFelsic + ejectBasalt) > 0.0) {
                const double meltTarget = std::min(ejectFelsic + ejectBasalt, c.meltThicknessM * effArea);
                const double meltShare = meltTarget / (ejectFelsic + ejectBasalt);
                const double meltBasalt = ejectBasalt * meltShare, meltFelsic = ejectFelsic * meltShare;
                ejectBasalt -= meltBasalt; ejectFelsic -= meltFelsic;
                totalMeltMoved += meltBasalt + meltFelsic;
                constexpr double ImpactSuperheatK = 200.0, FelsicSolidusK = 1050.0;
                const double localSurface = ctx.climate.surfaceKelvin
                    + (hasMantleTemp ? ctx.surfaceThermalResponse * double(ctx.mantleTemp[i]) : 0.0);
                const double basaltEnthalpy = petrology::SilicateFusionJkg
                    + petrology::SilicateHeatCapacity * (std::max(0.0, petrology::PrimordialSolidusK - localSurface) + ImpactSuperheatK);
                const double felsicEnthalpy = petrology::SilicateFusionJkg
                    + petrology::SilicateHeatCapacity * (std::max(0.0, FelsicSolidusK - localSurface) + ImpactSuperheatK);
                ctx.crust.magmaticCrust[i].lava.volume += meltBasalt;
                ctx.crust.magmaticCrust[i].lava.enthalpy += meltBasalt * petrology::BasaltDensity * basaltEnthalpy;
                ctx.crust.magmaticCrust[i].felsic.volume += meltFelsic;
                ctx.crust.magmaticCrust[i].felsic.enthalpy += meltFelsic * petrology::FelsicDensity * felsicEnthalpy;
            }
            if (damageLithosphere) {
                const double lidM = std::max(10'000.0, ctx.lid.solidLid.empty() ? ctx.lithosphereM : double(ctx.lid.solidLid[i]));
                const double penFrac = std::clamp((0.40 * R * bowlFrac) / lidM, 0.0, 1.0);
                ctx.tectonics.damage[i] = std::max(ctx.tectonics.damage[i], float(std::clamp(0.85 * penFrac * impactDamageScale, 0.0, 0.85)));
            }
            totalFelsicExc += ejectFelsic; totalBasaltExc += ejectBasalt; releasedWater += cut.water;
            ocean::placeSurfaceWater(ctx.ocean, ctx.hydrology.freshwaterCellM3, ctx.hydrology.freshwaterVolume, i, cut.water);
        }
        tectonics::releaseBoundWaterToSurface(ctx.crust.alteredCrust, ctx.boundWater,
                                              ctx.ocean.surfaceWater, releasedWater);
        // Giant impact ocean vaporization (Sleep et al. 1989; Zahnle & Sleep 2006):
        // ~15% of impact kinetic energy flash-boils ocean water into atmospheric vapor,
        // conserving total planetary water inventory identically and updating surface pressure.
        double boiled = 0.0;
        if (c.energyJoules >= 1.0e22 && ctx.ocean.surfaceWater > 0.0 && ctx.ocean.marineCellM3.size() == n) {
            constexpr double OceanHeatCoupling = 0.15, LiquidWaterHeatCapacityJkgK = 4184.0, WaterVaporizationJkg = 2.257e6;
            const double dT = std::max(0.0, ctx.boilingKelvin - ctx.climate.surfaceKelvin);
            const double jPerM3 = physics::LiquidEquivalentDensity * (LiquidWaterHeatCapacityJkgK * dT + WaterVaporizationJkg);
            double remainingBoil = std::min(ctx.ocean.surfaceWater, (OceanHeatCoupling * c.energyJoules) / jPerM3);
            const auto boilCells = [&](const std::vector<std::pair<size_t, double>>& cells) {
                for (const auto& [ci, _] : cells) {
                    if (remainingBoil <= 0.0) break;
                    const double take = std::min(ctx.ocean.marineCellM3[ci], remainingBoil);
                    ctx.ocean.marineCellM3[ci] -= take; remainingBoil -= take; boiled += take;
                }
            };
            boilCells(ws.cavity);
            boilCells(ws.collar);
            if (boiled > 0.0) {
                ctx.ocean.surfaceWater = std::max(0.0, ctx.ocean.surfaceWater - boiled);
                constexpr double PlanetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
                const auto boiling = radiation::surfaceBoilingPoint(
                    {ctx.co2Bar * 1.0e5, ctx.oxygenBar * 1.0e5},
                    std::max(0.0, ctx.waterInventory - (ctx.nonBoundRockWater + ctx.boundWater) - ctx.ocean.surfaceWater - ctx.iceSheetWater - ctx.escapedWater) * (physics::LiquidEquivalentDensity / PlanetArea));
                ctx.surfacePressurePa = boiling.surfacePressurePa; ctx.boilingKelvin = boiling.boilingKelvin;
            }
        }
        if (totalFelsicExc == 0.0 && totalBasaltExc == 0.0 && totalMeltMoved == 0.0 && boiled == 0.0) continue;
        if (totalFelsicExc > 0.0 || totalBasaltExc > 0.0) {
            for (const auto& [idx, weight] : ws.collar) {
                const double share = weight / collarWeightSum;
                ctx.crust.sediment[idx] += totalFelsicExc * share; ctx.crust.basaltSediment[idx] += totalBasaltExc * share;
            }
        }
        c.excavatedOnGrid = true; excavatedAny = true;
    }
    return excavatedAny;
}

} // namespace derivean::impacts
