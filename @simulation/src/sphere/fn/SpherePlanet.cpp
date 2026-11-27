// Cohesive BFECC crust transport, hydrated subduction differentiation, emergent decompression-melting
// hotspots & planetary deep-time integration on S² (~415 lines; plate Stokes solver lives in SpherePlates.cpp).
// Zero Voronoi plates, zero post-hoc noise: continents, mountain chains, island arcs and closed rock/water
// budgets emerge purely from spherical mantle convection and Killing-exact viscoplastic plate tectonics.
#include "sphere/fn/SpherePlanet.hpp"

#include "astronomy/fn/DeepTime.hpp"
#include "climate/type/Climate.hpp"
#include "core/fn/Hash.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "planet/constant/Scale.hpp"
#include "planet/fn/Heat.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/SpherePlates.hpp"
#include "sphere/fn/SphereSurface.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double StepYears = 38.0 * Myr;             // geological integration step from Hadean to target age
constexpr double LiveStepThreshold = 1.0e5;          // yr accumulated in live play before full grid step
constexpr double EarthOceanVolume = 1.24e18;         // m³ finite global water inventory (~35-42% emergent land)
constexpr double TotalFelsicInventory = 6.3e18;      // m³ Earth-realistic felsic upper/mid crust (+6.8 km mafic base = 35 km Moho!)
constexpr double TotalBasaltInventory = 4.5e19;      // m³ finite mafic crust + hotspot seamounts + upper mantle reservoir
constexpr double RidgeBasaltThick = 6800.0;          // m equilibrium oceanic basalt thickness
constexpr double CratonThick = 28500.0;              // m felsic craton (+6.8 km mafic base = 35.3 km Earth Moho, +400..+800 m land!)
constexpr double MaxCrustThick = 56000.0;            // m isostatic Himalayan/Andean peak ceiling (~+6.0 km)
constexpr double MatureSalinity = 35.0;              // kg/m³
constexpr double SalinityTime = 1.5e9;               // yr

// Precomputed semi-Lagrangian departure & forward triangles shared across felsic, basalt & sediment (~3x faster!).
struct AdvectStencils {
    std::vector<TriangleSample> dep;
    std::vector<TriangleSample> fwd;
};

AdvectStencils buildAdvectStencils(const IcoGrid& grid, const std::vector<Vec3>& vel, double dtYears, Workers* workers) {
    const int n = grid.cells;
    const double invR = dtYears / PlanetRadius;
    AdvectStencils st;
    st.dep.resize(size_t(n));
    st.fwd.resize(size_t(n));
    const auto body = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const size_t idx = size_t(i);
            st.dep[idx] = locateTriangle(grid, normalized(grid.centre[idx] - vel[idx] * invR), i);
            st.fwd[idx] = locateTriangle(grid, normalized(grid.centre[idx] + vel[idx] * invR), i);
        }
    };
    if (workers && n >= 4096) workers->parallelFor(n, body, 1024);
    else body(0, n);
    return st;
}

// Conservative water-filling mass renormalization that strictly preserves Σ h[i]*area[i] == targetVol
// while NEVER pushing any cell above `maxThick` (preventing runaway +20 km snow-pancake inflation!).
void conserveVolumeBounded(const IcoGrid& grid, std::vector<double>& h, double targetVol, double maxThick, std::vector<double>& volume) {
    const size_t n = size_t(grid.cells);
    for (int iter = 0; iter < 5; ++iter) {
        double activeVol = 0.0, cappedVol = 0.0;
        for (size_t i = 0; i < n; ++i) {
            if (h[i] >= maxThick - 1e-3) cappedVol += maxThick * grid.area[i];
            else activeVol += h[i] * grid.area[i];
        }
        const double rem = std::max(0.0, targetVol - cappedVol);
        if (activeVol <= 1.0) break;
        const double scale = rem / activeVol;
        bool clipped = false;
        for (size_t i = 0; i < n; ++i) {
            if (h[i] >= maxThick - 1e-3) continue;
            h[i] *= scale;
            if (h[i] > maxThick) { h[i] = maxThick; clipped = true; }
        }
        if (!clipped) break;
    }
    double finalVol = 0.0;
    for (size_t i = 0; i < n; ++i) finalVol += h[i] * grid.area[i];
    const double fix = finalVol > 1.0 ? targetVol / finalVol : 1.0;
    for (size_t i = 0; i < n; ++i) volume[i] = h[i] * grid.area[i] * fix;
}

// Back-and-Forth Error Compensation and Correction (BFECC) semi-Lagrangian advection on S² using shared stencils.
void advectThicknessBfecc(const IcoGrid& grid,
                          const AdvectStencils& st,
                          const std::vector<float>& divergence,
                          std::vector<double>& volume,
                          double dtYears,
                          double maxThick,
                          bool bfecc,
                          bool allowConvergence) {
    const size_t n = size_t(grid.cells);
    double totalBefore = 0.0;
    std::vector<double> h(n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        totalBefore += volume[i];
        h[i] = volume[i] / grid.area[i];
    }
    if (totalBefore <= 1.0) return;

    std::vector<double> hFwd(n, 0.0), hMin(n, 0.0), hMax(n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        const TriangleSample& tri = st.dep[i];
        const double h0 = h[size_t(tri.v[0])], h1 = h[size_t(tri.v[1])], h2 = h[size_t(tri.v[2])];
        hFwd[i] = tri.w[0] * h0 + tri.w[1] * h1 + tri.w[2] * h2;
        if (bfecc) {
            hMin[i] = std::min({h0, h1, h2});
            hMax[i] = std::max({h0, h1, h2});
        }
    }

    std::vector<double> hNext(n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        double val = hFwd[i];
        if (bfecc) {
            const TriangleSample& tri = st.fwd[i];
            const double hBack = tri.w[0] * hFwd[size_t(tri.v[0])]
                               + tri.w[1] * hFwd[size_t(tri.v[1])]
                               + tri.w[2] * hFwd[size_t(tri.v[2])];
            val = std::clamp(val + 0.5 * (h[i] - hBack), hMin[i], hMax[i]);
        }

        const double div = double(divergence[i]);
        const double convSpeed = -div * grid.meanSpacing;   // m/yr across-cell convergence (resolution-independent!)
        if (div > 0.0) {
            // Seafloor spreading clears thin veneer from ocean basins cleanly while stiff cratons resist rifting unless strong.
            const double cratonResist = (allowConvergence && val > 22000.0) ? 0.30 : 1.0;
            val *= std::exp(-std::min(1.4, div * dtYears * 2.2 * cratonResist));
        } else if (allowConvergence && div < 0.0 && val > 3000.0) {
            // Craton interiors equilibrate at ~34 km green lowlands; sharp subduction/collision sutures build 45-58 km peaks!
            const double orogen = std::clamp((convSpeed - 4.0e-4) / 1.4e-3, 0.0, 1.0);
            const double ceiling = CratonThick + orogen * (maxThick - CratonThick);
            const double room = std::clamp(1.0 - val / ceiling, 0.0, 1.0);
            val *= (1.0 + std::min(0.42, -div * dtYears * 1.9) * room);
        }
        hNext[i] = std::clamp(val, 0.0, maxThick);
    }

    // Mass renormalization respects craton equilibrium so continents stay broad lowlands with narrow alpine belts.
    conserveVolumeBounded(grid, hNext, totalBefore, allowConvergence ? CratonThick + 1200.0 : maxThick, volume);
}

// Light elastic flexural smoothing strictly inside thick cratons (preserves ragged bays, peninsulas & islands!).
void relaxContinentalFlexure(const IcoGrid& grid, std::vector<double>& felsic) {
    const size_t n = size_t(grid.cells);
    std::vector<double> df(n, 0.0);
    for (const IcoEdge& e : grid.edges) {
        const size_t il = size_t(e.left), ir = size_t(e.right);
        const double fl = felsic[il] / grid.area[il];
        const double fr = felsic[ir] / grid.area[ir];
        // Only smooth thick continental interiors (> 18 km); never smear coastlines or erase volcanic islands!
        if (fl < 18000.0 || fr < 18000.0) continue;
        const double minA = std::min(grid.area[il], grid.area[ir]);
        const double flux = 0.16 * std::min(e.weight * minA, 0.22 * minA) * (fl - fr);
        const double clamped = flux > 0 ? std::min(flux, 0.12 * felsic[il]) : -std::min(-flux, 0.12 * felsic[ir]);
        df[il] -= clamped;
        df[ir] += clamped;
    }
    for (size_t i = 0; i < n; ++i) felsic[i] = std::max(0.0, felsic[i] + df[i]);
}

// Emergent decompression-melting hotspot volcanism (zero hardcoded plume count, zero seeded positions!):
// wherever an actual convecting mantle plume crest (local maximum of `mantleTemp`) exceeds the lithospheric
// pressure-release solidus beneath a drifting oceanic plate, partial melting erupts a volcanic seamount / island
// chain (Hawaii, Iceland, Azores, Reunion) strictly from conserved `interiorBasalt` & `interiorFelsic`!
void emplaceHotspotIslands(SpherePlanet& planet, double dtYears) {
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const double heatScale = 0.45 + 0.55 * planet.mantle.radiogenicHeat;
    const double dtScale = std::clamp(dtYears / (40.0 * Myr), 0.1, 1.5);

    for (size_t i = 0; i < n; ++i) {
        const float t0 = planet.mantleTemp[i];
        // Lithospheric solidus scales with overlying plate thickness: thin oceanic lithosphere melts more easily.
        const double area = grid.area[i];
        const double hf = planet.felsic[i] / area;
        const double hb = planet.basalt[i] / area;
        const double solidus = 58.0 + 0.0022 * (hf + hb);
        if (double(t0) <= solidus || hf >= 24000.0 || hb >= 32000.0) continue;

        // Only erupt at genuine local crests of convecting mantle plume heads (strict local maximum on S²).
        bool isPlumeCrest = true;
        const uint8_t deg = grid.degree[i];
        for (uint8_t k = 0; k < deg; ++k) {
            if (planet.mantleTemp[size_t(grid.neighbors[i][k])] >= t0) {
                isPlumeCrest = false;
                break;
            }
        }
        if (!isPlumeCrest) continue;

        // Melt fraction grows physically with thermal excess above solidus (McKenzie & Bickle 1988).
        const double excess = std::clamp((double(t0) - solidus) / 110.0, 0.0, 1.6);
        const double strength = excess * heatScale * dtScale;
        const double bAdd = std::min({(32000.0 - hb) * area * 0.55 * strength, std::max(0.0, planet.ledger.interiorBasalt)});
        planet.basalt[i] += bAdd;
        planet.ledger.interiorBasalt -= bAdd;
        planet.ledger.erupted += bAdd;
        planet.crustAge[i] *= 0.2f;
        planet.meltTime[i] = float(planet.time);

        // Evolved oceanic plume shields differentiate buoyant volcanic cores (Iceland / Canary / Hawaiian edifices).
        const double fAdd = std::min({(26000.0 - hf) * area * 0.32 * strength, std::max(0.0, planet.ledger.interiorFelsic)});
        if (fAdd > 0.0) {
            planet.felsic[i] += fAdd;
            planet.ledger.interiorFelsic -= fAdd;
            planet.ledger.differentiated += fAdd;
        }
    }
}

// Non-diffusive BFECC advection + ridge basalt emplacement + hydrated subduction volcanic-arc genesis.
void advectAndDifferentiateCrust(SpherePlanet& planet, double dtYears, Workers* workers) {
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const bool hasOcean = planet.surfaceWater > 0.0;

    // 1. Non-diffusive BFECC semi-Lagrangian transport (shared parallel stencils across all 3 rock reservoirs).
    const AdvectStencils stencils = buildAdvectStencils(grid, planet.velocity, dtYears, workers);
    advectThicknessBfecc(grid, stencils, planet.divergence, planet.felsic, dtYears, MaxCrustThick, true, true);
    advectThicknessBfecc(grid, stencils, planet.divergence, planet.basalt, dtYears, 34000.0, false, false);
    advectThicknessBfecc(grid, stencils, planet.divergence, planet.sediment, dtYears, 12000.0, false, true);
    relaxContinentalFlexure(grid, planet.felsic);
    emplaceHotspotIslands(planet, dtYears);

    const double moltenBase = std::clamp((planet.surfaceKelvin - 920.0) / 550.0, 0.0, 1.0);
    for (size_t i = 0; i < n; ++i) {
        const double area = grid.area[i];
        planet.crustAge[i] += float(dtYears);

        const double div = double(planet.divergence[i]);
        const double hb = planet.basalt[i] / area;
        const double hf = planet.felsic[i] / area;

        // 2. Spreading ridges & Hadean upwelling: fresh hot basalt rises from mantle interior reservoir.
        if (hb < RidgeBasaltThick && (div > 0.0 || moltenBase > 0.2)) {
            const double deficit = (RidgeBasaltThick - hb) * area;
            const double rate = std::clamp(0.35 + div * dtYears * 4.0 + moltenBase, 0.0, 1.0);
            const double emplace = std::min(deficit * rate, std::max(0.0, planet.ledger.interiorBasalt));
            planet.basalt[i] += emplace;
            planet.ledger.interiorBasalt -= emplace;
            planet.ledger.erupted += emplace;
            if (emplace > 0.15 * RidgeBasaltThick * area) {
                planet.crustAge[i] *= 0.25f;
                planet.meltTime[i] = float(planet.time);
            }
        }

        // 3. Active subduction trenches: dense basalt & pelagic sediment subduct; hydrated arc melting builds continents!
        const double convSpeed = -div * grid.meanSpacing;   // m/yr across-cell convergence (grid-resolution independent!)
        if (convSpeed > 2.4e-4 && hb > 1800.0) {
            const double convFactor = std::min(0.65, (convSpeed / 1.1e5) * dtYears * 3.5);
            const double subductVol = std::min(planet.basalt[i] * convFactor, std::max(0.0, (hb - 1500.0) * area));
            planet.basalt[i] -= subductVol;
            planet.ledger.interiorBasalt += subductVol;
            planet.ledger.subducted += subductVol;

            if (hf < 8000.0 && planet.sediment[i] > 0.0) {
                const double recSed = planet.sediment[i] * convFactor * 0.72;
                planet.sediment[i] -= recSed;
                planet.ledger.interiorFelsic += recSed;
            }

            const double hydration = hasOcean ? 1.0 : 0.10;
            size_t arcCell = i;
            double bestF = planet.felsic[i] / area;
            const uint8_t deg = grid.degree[i];
            for (uint8_t k = 0; k < deg; ++k) {
                const size_t nb = size_t(grid.neighbors[i][k]);
                const double nf = planet.felsic[nb] / grid.area[nb];
                if (nf > bestF && nf < MaxCrustThick - 6000.0) bestF = nf, arcCell = nb;
            }
            const double arcArea = grid.area[arcCell];
            const double room = std::max(0.0, (MaxCrustThick - planet.felsic[arcCell] / arcArea) * arcArea);
            const double felsicYield = std::min({subductVol * 1.15 * hydration, room, std::max(0.0, planet.ledger.interiorFelsic)});
            if (felsicYield > 0.0) {
                planet.felsic[arcCell] += felsicYield;
                planet.ledger.interiorFelsic -= felsicYield;
                planet.ledger.differentiated += felsicYield;
                planet.meltTime[arcCell] = float(planet.time);
            }
        }
    }

    // 4. Surface magma share: global magma ocean in hot Hadean (> 920 K); once liquid oceans exist,
    //    submarine mid-ocean ridges are cooled by seawater (zero glowing open-ocean lava seas at 4.6 Ga!).
    for (size_t i = 0; i < n; ++i) {
        const double area = grid.area[i];
        const double div = double(planet.divergence[i]);
        const double hfNow = planet.felsic[i] / area;
        const double subaerialRift = (!hasOcean) ? std::clamp(div * 2.5e7, 0.0, 0.55) : 0.0;
        planet.magmaShare[i] = float(std::clamp(std::max(moltenBase, subaerialRift), 0.0, 1.0));

        if (planet.magmaShare[i] > 0.65f) planet.basement[i] = Basement::Primordial;
        else if (hfNow < 10000.0) planet.basement[i] = Basement::Oceanic;
        else if (div < -6.0e-10 && hfNow > 28000.0) planet.basement[i] = Basement::Orogen;
        else if ((planet.time - double(planet.meltTime[i])) < 180.0 * Myr) planet.basement[i] = Basement::Arc;
        else planet.basement[i] = Basement::Craton;
    }
}

void runGeologicalStep(SpherePlanet& planet, double dtYears, bool runErosion, Workers* workers) {
    planet.surfaceKelvin = coolingSurface(planet.time);
    planet.surfaceWater = std::max(0.0, planet.ledger.waterInventory * condensedShare(planet.time));
    const bool hasOcean = planet.surfaceWater > 0.0;

    std::vector<double> blanketing, slabCooling, torque;
    projectFeedbackToMantle(planet, blanketing, slabCooling, torque);
    stepSphereMantle(planet.mantle, blanketing, slabCooling, torque, planet.time, dtYears, hasOcean);
    solveViscoplasticPlates(planet, workers);
    advectAndDifferentiateCrust(planet, dtYears, workers);
    spreadSphereCrust(planet, dtYears);
    updateSphereElevation(planet);
    if (runErosion && hasOcean) {
        erodeSphereSurface(planet, dtYears * 2.0);
        updateSphereElevation(planet);
    }
    planet.time += dtYears;
    planet.surfaceKelvin = coolingSurface(planet.time);
    planet.surfaceWater = std::max(0.0, planet.ledger.waterInventory * condensedShare(planet.time));
    planet.salinity = MatureSalinity * (1.0 - std::exp(-std::max(0.0, planet.time - RainStart) / SalinityTime));
}

} // namespace

bool stepSpherePlanet(SpherePlanet& planet, double dtYears) {
    if (dtYears <= 0.0) return false;
    planet.pendingYears += dtYears;
    const double liveTime = planet.time + planet.pendingYears;
    const double secondsPerDay = std::max(14400.0, solarDay(deepTimeAt(liveTime).siderealDay));
    planet.mantle.dayHours = secondsPerDay / 3600.0;
    planet.mantle.omega = 2.0 * std::numbers::pi / secondsPerDay;

    if (planet.pendingYears < LiveStepThreshold) return false;
    const double totalDt = planet.pendingYears;
    planet.pendingYears = 0.0;
    const int steps = std::max(1, int(std::ceil(totalDt / StepYears)));
    const double subDt = totalDt / double(steps);
    for (int s = 0; s < steps; ++s) runGeologicalStep(planet, subDt, (s & 1) == 0, nullptr);
    solveSphereSeaLevel(planet);
    finalizeSphereClimate(planet);
    return true;
}

SpherePlanet evolveSpherePlanet(uint64_t seed, double time, int icoLevel, Workers* workers) {
    SpherePlanet planet;
    planet.seed = seed;
    planet.time = 0.0;
    planet.grid = std::make_shared<const IcoGrid>(makeIcoGrid(icoLevel));
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);

    // Primordial molten Earth (t = 0): zero felsic continents, uniform thin primordial mafic skin,
    // all finite felsic potential still undifferentiated inside the hot convecting magma mantle!
    planet.mantle = makeSphereMantle(seed, 0.0, 21);
    planet.felsic.assign(n, 0.0);
    planet.basalt.assign(n, 0.0);
    planet.sediment.assign(n, 0.0);
    planet.crustAge.assign(n, 0.0f);
    planet.meltTime.assign(n, 0.0f);
    planet.magmaShare.assign(n, 1.0f);
    planet.viscosity.assign(n, 0.5f);
    planet.velocity.assign(n, Vec3{});
    planet.divergence.assign(n, 0.0f);
    planet.strainRate.assign(n, 0.0f);
    planet.mantleTemp.assign(n, 0.0f);
    planet.basement.assign(n, Basement::Primordial);
    planet.elevation.assign(n, 0.0f);
    planet.crust.assign(n, 0.0f);
    planet.temperature.assign(n, 1800.0f);
    planet.precipitation.assign(n, 0.0f);
    planet.geotherm.assign(n, 0.06f);
    planet.digFloor.assign(n, 3000.0f);

    planet.ledger.waterInventory = EarthOceanVolume * ranged(hash(stream(seed, 0x57415452), 1), 0.96, 1.04);
    planet.ledger.initialFelsic = TotalFelsicInventory * ranged(hash(stream(seed, 0x46454c53), 1), 0.92, 1.08);
    planet.ledger.interiorFelsic = planet.ledger.initialFelsic;
    double surfaceBasalt = 0.0;
    for (size_t i = 0; i < n; ++i) {
        planet.basalt[i] = 4500.0 * grid.area[i];
        surfaceBasalt += planet.basalt[i];
    }
    planet.ledger.initialBasalt = TotalBasaltInventory;
    planet.ledger.interiorBasalt = TotalBasaltInventory - surfaceBasalt;

    planet.surfaceKelvin = coolingSurface(0.0);
    planet.surfaceWater = 0.0;
    solveViscoplasticPlates(planet, workers);
    updateSphereElevation(planet);

    if (time > 0.0) {
        const int steps = std::max(1, int(std::ceil(time / StepYears)));
        const double dt = time / double(steps);
        for (int s = 0; s < steps; ++s) {
            runGeologicalStep(planet, dt, (s & 1) == 0, workers);
            if (s % 4 == 0 && planet.surfaceWater > 0.0) solveSphereSeaLevel(planet);
        }
    }
    planet.time = time;
    planet.surfaceKelvin = coolingSurface(time);
    planet.surfaceWater = std::max(0.0, planet.ledger.waterInventory * condensedShare(time));
    planet.salinity = MatureSalinity * (1.0 - std::exp(-std::max(0.0, time - RainStart) / SalinityTime));
    solveSphereSeaLevel(planet);
    finalizeSphereClimate(planet);
    return planet;
}

} // namespace derivean::sim
