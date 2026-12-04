#include "impacts/fn/Impacts.hpp"
#include "impacts/fn/ImpactInternal.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Water.hpp"
#include "planet/fn/PlanetWater.hpp"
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

bool applyCratersToPlanet(planet::Planet& planet) {
    if (!planet.grid || planet.impacts.craters.empty()) return false;
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    if (planet.crust.felsic.size() != n || planet.crust.basalt.size() != n || planet.crust.sediment.size() != n) return false;
    if (planet.crust.basaltSediment.size() != n) planet.crust.basaltSediment.assign(n, 0.0);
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

    for (ImpactCrater& c : planet.impacts.craters) {
        if (c.excavationAttempted || c.excavatedOnGrid) continue;
        c.excavationAttempted = true;
        const double minResolvedRadiusM = std::max(25'000.0, 0.25 * grid.meanSpacing);
        if (c.radiusM < minResolvedRadiusM || c.freshness < 0.12) continue;

        const double R = c.radiusM;
        const double ell = std::clamp(c.ellipticity, 1.0, 2.4);
        const double aSemi = R * std::sqrt(ell);
        const double bSemi = R / std::sqrt(ell);
        const double outerR = std::min({c.ejectaRadiusM, 2.6 * aSemi, std::numbers::pi * geometry::PlanetRadius});
        const double cosOuter = core::exact::cos(std::min(std::numbers::pi, outerR / geometry::PlanetRadius));
        const int32_t seedCell = grid::locateCell(grid, c.unitDir);
        const auto envCenter = impactEnvironment(planet, size_t(seedCell));
        // Scale transient cavity excavation depth by local Airy rebound factor 1/(1 - rho_c/rho_m)
        // so post-Airy-rebound giant basins match c.depthM instead of rebounding to ~450 m (W4-C3).
        const double airyFactor = 1.0 / (1.0 - std::clamp(envCenter.rockDensityKgM3 / petrology::MantleDensity, 0.5, 0.92));
        const double maxExcDepth = std::min({c.depthM * airyFactor * c.freshness, 0.28 * (2.0 * R), 25'000.0});
        const geometry::Vec3 fwd = length(c.impactDirTangent) > 0.5 ? projectTangent(c.impactDirTangent, c.unitDir) : geometry::Vec3{};
        const geometry::Vec3 side = length(fwd) > 0.5 ? cross(c.unitDir, fwd) : geometry::Vec3{};
        const double obliq = smooth01(35.0, 10.0, c.impactAngleDeg);

        // Local BFS outward from seedCell visits only cells inside outerR (~10-500 cells)
        // rather than scanning the entire planetary grid per crater.
        ws.cavity.clear();
        ws.collar.clear();
        ws.queue.clear();
        if (++ws.epoch == 0) {
            ws.stamp.assign(n, 0);
            ws.epoch = 1;
        }
        double collarWeightSum = 0.0;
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
            const double r = core::exact::acos(std::clamp(cd, -1.0, 1.0)) * geometry::PlanetRadius;
            double rho = r / R;
            double azimuthW = 1.0;
            if (length(fwd) > 0.5 && r > 1.0) {
                const geometry::Vec3 radDir = projectTangent(grid.centre[i] - c.unitDir * cd, c.unitDir);
                const double cosPhi = std::clamp(dot(radDir, fwd), -1.0, 1.0);
                const double sinPhi = std::clamp(dot(radDir, side), -1.0, 1.0);
                const double xPar = r * cosPhi;
                const double xPerp = r * sinPhi;
                rho = std::sqrt((xPar / aSemi) * (xPar / aSemi) + (xPerp / bSemi) * (xPerp / bSemi));
                // Oblique butterfly ejecta redistribution on macro IcoGrid (Schultz & Gault 1990).
                azimuthW = std::max(0.15, 1.0 + obliq * (0.45 * (sinPhi * sinPhi - 0.5) + 0.35 * cosPhi
                                                         - 0.55 * smooth01(-0.35, -0.95, cosPhi)));
            }

            if (rho < 0.88) {
                const double bowlFrac = 1.0 - (rho / 0.88) * (rho / 0.88);
                ws.cavity.emplace_back(i, bowlFrac);
            } else if (r <= outerR) {
                // Housen et al. (1983) / Schultz & Gault (1990) asymmetric ejecta blanket weight ~ azimuthW * rho^-3 * area.
                const double w = grid.area[i] * azimuthW / core::exact::pow(std::max(0.90, rho), 3.0);
                ws.collar.emplace_back(i, w);
                collarWeightSum += w;
            }
        }

        if (collarWeightSum <= 0.0 || ws.cavity.empty()) continue;

        double totalFelsicExc = 0.0;
        double totalBasaltExc = 0.0;
        double totalMeltMoved = 0.0;
        double releasedWater = 0.0;
        const bool emplaceMelt = c.meltThicknessM > 0.0 && c.energyJoules > 0.0;
        if (emplaceMelt && planet.crust.magmaticCrust.size() != n) planet.crust.magmaticCrust.resize(n);
        // Whole-lithosphere shock-fracture damage scales with fracture penetration depth (~0.40 * R)
        // relative to local lithospheric thickness and basin-forming impact energy >= 1e22 J
        // (Melosh 1989; O'Neill et al. 2017, credits/planet.md), so moderate craters do not
        // punch uncoupled holes through mature plates while giant basins still nucleate weak zones.
        const bool damageLithosphere = c.energyJoules >= 1.0e22 && planet.tectonics.damage.size() == n;
        const double impactDamageScale = damageLithosphere
            ? (0.25 + 0.75 * std::clamp((core::exact::log10(c.energyJoules) - 22.0) / 2.0, 0.0, 1.0))
            : 0.0;
        const bool hasMantleTemp = planet.mantleTemp.size() == n;
        for (const auto& [i, bowlFrac] : ws.cavity) {
            double rockVolume = maxExcDepth * bowlFrac * grid.area[i];
            if (!planet.crust.magmaticCrust.empty()) {
                const auto& magma = planet.crust.magmaticCrust[i];
                rockVolume = std::max(0.0, rockVolume - magma.lava.volume);
                // The excavation solver transports solid sediment. It stops
                // at an intrusion instead of taking the residue under it.
                if (magma.intrusion.volume + magma.felsic.volume > 0.0)
                    rockVolume = std::min(rockVolume, tectonics::sedimentVolume(planet.crust, i) + planet.crust.felsic[i] + planet.crust.basalt[i]);
            }
            const auto cut = tectonics::cutSurface(planet.crust, planet.grid->area, i, rockVolume);
            double ejectFelsic = cut.felsic;
            double ejectBasalt = cut.basalt;
            // Authoritative impact melt sheet emplacement into magmaticCrust (Grieve & Cintala 1992):
            // enthalpy is referenced to localSurface matching SphereHeatPipes.cpp.
            if (emplaceMelt && (ejectFelsic + ejectBasalt) > 0.0) {
                const double meltTarget = std::min(ejectFelsic + ejectBasalt, c.meltThicknessM * bowlFrac * grid.area[i]);
                const double meltShare = meltTarget / (ejectFelsic + ejectBasalt);
                const double meltBasalt = ejectBasalt * meltShare;
                const double meltFelsic = ejectFelsic * meltShare;
                ejectBasalt -= meltBasalt;
                ejectFelsic -= meltFelsic;
                totalMeltMoved += meltBasalt + meltFelsic;
                constexpr double ImpactSuperheatK = 200.0;
                constexpr double FelsicSolidusK = 1050.0;
                const double localSurface = planet.climate.surfaceKelvin
                    + (hasMantleTemp ? planet.state.surfaceThermalResponse * double(planet.mantleTemp[i]) : 0.0);
                const double basaltEnthalpy = petrology::SilicateFusionJkg
                    + petrology::SilicateHeatCapacity * (std::max(0.0, petrology::PrimordialSolidusK - localSurface) + ImpactSuperheatK);
                const double felsicEnthalpy = petrology::SilicateFusionJkg
                    + petrology::SilicateHeatCapacity * (std::max(0.0, FelsicSolidusK - localSurface) + ImpactSuperheatK);
                planet.crust.magmaticCrust[i].lava.volume += meltBasalt;
                planet.crust.magmaticCrust[i].lava.enthalpy += meltBasalt * petrology::BasaltDensity * basaltEnthalpy;
                planet.crust.magmaticCrust[i].felsic.volume += meltFelsic;
                planet.crust.magmaticCrust[i].felsic.enthalpy += meltFelsic * petrology::FelsicDensity * felsicEnthalpy;
            }
            if (damageLithosphere) {
                const double lidM = std::max(10'000.0,
                    planet.lid.solidLid.empty() ? planet.state.lithosphereM : double(planet.lid.solidLid[i]));
                const double penFrac = std::clamp((0.40 * R * bowlFrac) / lidM, 0.0, 1.0);
                const float dmg = float(std::clamp(0.85 * penFrac * impactDamageScale, 0.0, 0.85));
                planet.tectonics.damage[i] = std::max(planet.tectonics.damage[i], dmg);
            }
            totalFelsicExc += ejectFelsic;
            totalBasaltExc += ejectBasalt;
            releasedWater += cut.water;
            ocean::placeSurfaceWater(planet.ocean, planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterVolume, i, cut.water);
        }
        tectonics::releaseBoundWaterToSurface(planet.crust.alteredCrust, planet.ledger.boundWater,
                                              planet.ocean.surfaceWater, releasedWater);
        // Giant impact ocean vaporization (Sleep et al. 1989; Zahnle & Sleep 2006):
        // ~15% of impact kinetic energy flash-boils ocean water into atmospheric vapor,
        // conserving total planetary water inventory identically and updating surface pressure.
        double boiled = 0.0;
        if (c.energyJoules >= 1.0e22 && planet.ocean.surfaceWater > 0.0 && planet.ocean.marineCellM3.size() == n) {
            constexpr double OceanHeatCoupling = 0.15;
            constexpr double LiquidWaterHeatCapacityJkgK = 4184.0;
            constexpr double WaterVaporizationJkg = 2.257e6;
            const double dT = std::max(0.0, planet.state.boilingKelvin - planet.climate.surfaceKelvin);
            const double jPerM3 = physics::LiquidEquivalentDensity * (LiquidWaterHeatCapacityJkgK * dT + WaterVaporizationJkg);
            double remainingBoil = std::min(planet.ocean.surfaceWater, (OceanHeatCoupling * c.energyJoules) / jPerM3);
            for (const auto& [i, bowlFrac] : ws.cavity) {
                if (remainingBoil <= 0.0) break;
                const double take = std::min(planet.ocean.marineCellM3[i], remainingBoil);
                planet.ocean.marineCellM3[i] -= take;
                remainingBoil -= take;
                boiled += take;
            }
            for (const auto& [idx, weight] : ws.collar) {
                if (remainingBoil <= 0.0) break;
                const double take = std::min(planet.ocean.marineCellM3[idx], remainingBoil);
                planet.ocean.marineCellM3[idx] -= take;
                remainingBoil -= take;
                boiled += take;
            }
            if (boiled > 0.0) {
                planet.ocean.surfaceWater = std::max(0.0, planet.ocean.surfaceWater - boiled);
                constexpr double PlanetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
                const auto boiling = radiation::surfaceBoilingPoint(
                    {planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5},
                    planet::vaporWaterVolume(planet) * (physics::LiquidEquivalentDensity / PlanetArea));
                planet.state.surfacePressurePa = boiling.surfacePressurePa;
                planet.state.boilingKelvin = boiling.boilingKelvin;
            }
        }
        if (totalFelsicExc == 0.0 && totalBasaltExc == 0.0 && totalMeltMoved == 0.0 && boiled == 0.0) continue;
        if (totalFelsicExc > 0.0 || totalBasaltExc > 0.0) {
            for (const auto& [idx, weight] : ws.collar) {
                const double share = weight / collarWeightSum;
                planet.crust.sediment[idx] += totalFelsicExc * share;
                planet.crust.basaltSediment[idx] += totalBasaltExc * share;
            }
        }
        c.excavatedOnGrid = true;
        excavatedAny = true;
    }
    return excavatedAny;
}

} // namespace derivean::impacts
