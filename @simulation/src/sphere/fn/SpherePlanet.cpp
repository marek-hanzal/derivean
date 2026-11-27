// Cohesive viscoplastic self-consistent plate tectonics & finite mass/energy evolution on S² (~430 lines).
// Zero Voronoi plates: plates, ridges, trenches, continents and Wilson cycles emerge purely from
// spherical mantle convection, planetary rotation Ω(t) and yield-stress lithosphere (van Heck & Tackley 2008).
#include "sphere/fn/SpherePlanet.hpp"

#include "astronomy/fn/DeepTime.hpp"
#include "climate/type/Climate.hpp"
#include "core/fn/Hash.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "planet/constant/Scale.hpp"
#include "planet/fn/Heat.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/SphereSurface.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double StepYears = 15.0 * Myr;             // geological integration step from Hadean to target age
constexpr double LiveStepThreshold = 1.0e5;          // yr accumulated in live play before full grid step
constexpr double EarthOceanVolume = 1.335e18;        // m³ finite global water inventory
constexpr double TotalFelsicInventory = 8.4e18;      // m³ Earth continental crust + shelves (~29-33% land)
constexpr double TotalBasaltInventory = 4.2e19;      // m³ finite mafic crust + upper mantle basalt reservoir
constexpr double RidgeBasaltThick = 6800.0;          // m equilibrium oceanic basalt thickness
constexpr double MaxCrustThick = 68000.0;            // m isostatic mountain ceiling
constexpr double MatureSalinity = 35.0;              // kg/m³
constexpr double SalinityTime = 1.5e9;               // yr

// Projects continental thermal blanketing, cold slab cooling and lateral viscosity-gradient torque
// from the IcoGrid lithosphere back onto the spectral mantle grid (Wilson cycle + poloidal↔toroidal coupling).
void projectFeedbackToMantle(const SpherePlanet& planet,
                             std::vector<double>& blanketing,
                             std::vector<double>& slabCooling,
                             std::vector<double>& torque) {
    const SpectralBasis& b = planet.mantle.basis;
    const IcoGrid& grid = *planet.grid;
    const size_t nGrid = size_t(b.nLat) * size_t(b.nLon);
    blanketing.assign(nGrid, 0.0);
    slabCooling.assign(nGrid, 0.0);
    torque.assign(nGrid, 0.0);
    std::vector<double> wSum(nGrid, 0.0);

    for (int32_t c = 0; c < grid.cells; ++c) {
        const size_t i = size_t(c);
        const Vec3 u = grid.centre[i];
        const double lat = std::asin(std::clamp(u.z, -1.0, 1.0));
        double lon = std::atan2(u.y, u.x);
        if (lon < 0) lon += 2.0 * std::numbers::pi;
        int j = 0;
        while (j + 1 < b.nLat && b.lat[size_t(j + 1)] > lat) ++j;
        const int ii = int(std::floor(lon / (2.0 * std::numbers::pi) * double(b.nLon))) % b.nLon;
        const size_t idx = size_t(j) * size_t(b.nLon) + size_t(ii);

        const double hf = planet.felsic[i] / grid.area[i];
        const double blanket = std::clamp((hf - 10000.0) / 28000.0, 0.0, 1.0);
        const double conv = std::max(0.0, -double(planet.divergence[i])) * (1.0 - blanket);
        const double slab = std::clamp(conv * 2.5e7, 0.0, 1.0);

        // Lateral viscosity gradient ∇η × v drives toroidal plate rotation & transform faults (van Heck & Tackley 2008).
        double torqueVal = 0.0;
        const uint8_t deg = grid.degree[i];
        const double eta0 = double(planet.viscosity[i]);
        for (uint8_t k = 0; k < deg; ++k) {
            const size_t nb = size_t(grid.neighbors[i][k]);
            const Vec3 dr = grid.centre[nb] - u;
            const double dEta = double(planet.viscosity[nb]) - eta0;
            torqueVal += dot(u, cross(dr * dEta, planet.velocity[i]));
        }
        const double w = grid.area[i];
        blanketing[idx] += w * blanket;
        slabCooling[idx] += w * slab;
        torque[idx] += w * std::clamp(torqueVal * 1.4e-13, -1.5e-14, 1.5e-14);
        wSum[idx] += w;
    }
    for (size_t k = 0; k < nGrid; ++k) {
        if (wSum[k] > 0.0) {
            const double inv = 1.0 / wSum[k];
            blanketing[k] *= inv;
            slabCooling[k] *= inv;
            torque[k] *= inv;
        }
    }
}

// Self-consistent viscoplastic yield-stress plate solver on the orthogonal IcoGrid (van Heck & Tackley 2008).
// Rigid low-strain interiors transmit momentum coherently; high-strain zones yield and localise into narrow boundaries.
void solveViscoplasticPlates(SpherePlanet& planet) {
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const double yieldStress = planet.mantle.yieldStress;

    std::vector<Vec3> basal(n);
    std::vector<double> thermalEta(n);
    for (size_t i = 0; i < n; ++i) {
        const MantleSample ms = sampleMantleAt(planet.mantle, grid.centre[i]);
        basal[i] = ms.velocity;
        planet.mantleTemp[i] = float(ms.temp);
        const double cold = std::clamp(1.0 - double(planet.magmaShare[i]), 0.05, 1.0);
        const double hf = planet.felsic[i] / grid.area[i];
        const double craton = std::clamp((hf - 10000.0) / 22000.0, 0.0, 1.0);
        const double thick = std::clamp((planet.felsic[i] + planet.basalt[i]) / (grid.area[i] * 25000.0), 0.25, 2.5);
        // Cold cratonic continents are stiff coherent plates that resist internal compression (van Heck & Tackley 2008).
        thermalEta[i] = 0.4 + 4.5 * cold * cold * thick + 8.0 * craton * cold;
        planet.velocity[i] = basal[i];
        planet.viscosity[i] = float(thermalEta[i]);
    }

    // 4 Picard iterations of strain-rate-dependent effective viscosity η_eff = min(η_T, σ_y / (2 ε̇_II)).
    std::vector<Vec3> nextVel(n);
    for (int iter = 0; iter < 4; ++iter) {
        for (size_t i = 0; i < n; ++i) {
            double s2 = 0.0;
            const uint8_t deg = grid.degree[i];
            for (uint8_t k = 0; k < deg; ++k) {
                const size_t nb = size_t(grid.neighbors[i][k]);
                const double dv = length(planet.velocity[nb] - planet.velocity[i]);
                const double dist = std::max(1e3, length(grid.centre[nb] - grid.centre[i]) * PlanetRadius);
                s2 += (dv / dist) * (dv / dist);
            }
            const double epsII = std::sqrt(s2 / std::max<uint8_t>(1, deg));
            planet.strainRate[i] = float(epsII);
            const double plasticEta = yieldStress / (2.0 * epsII * 1.4e7 + 0.08);
            planet.viscosity[i] = float(std::clamp(std::min(thermalEta[i], plasticEta), 0.08, 12.0));
        }

        // Rigid-interior momentum coupling across orthogonal Voronoi edges.
        for (size_t i = 0; i < n; ++i) {
            const Vec3 u = grid.centre[i];
            Vec3 num = basal[i] * 0.65;
            double den = 0.65;
            const uint8_t deg = grid.degree[i];
            const double etaI = double(planet.viscosity[i]);
            for (uint8_t k = 0; k < deg; ++k) {
                const size_t nb = size_t(grid.neighbors[i][k]);
                const double etaEdge = std::sqrt(etaI * double(planet.viscosity[nb]));
                const double w = 0.28 * etaEdge;
                num = num + planet.velocity[nb] * w;
                den += w;
            }
            Vec3 v = num * (1.0 / den);
            v = v - u * dot(v, u);   // project strictly tangent to S²
            nextVel[i] = v;
        }
        planet.velocity.swap(nextVel);
    }

    // Compute emergent finite-volume divergence ∇·v = (1/A_c) Σ_e l_e (v_avg · n_e) on every cell.
    planet.divergence.assign(n, 0.0f);
    for (const IcoEdge& e : grid.edges) {
        const size_t il = size_t(e.left), ir = size_t(e.right);
        const Vec3 vAvg = (planet.velocity[il] + planet.velocity[ir]) * 0.5;
        const double flux = dot(vAvg, e.normal) * e.length;
        planet.divergence[il] += float(flux / grid.area[il]);
        planet.divergence[ir] -= float(flux / grid.area[ir]);
    }
}

// Conservative upwind finite-volume transport + ridge basalt emplacement + hydrated subduction felsic genesis.
void advectAndDifferentiateCrust(SpherePlanet& planet, double dtYears) {
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const bool hasOcean = planet.surfaceWater > 0.0;

    std::vector<double> df(n, 0.0), db(n, 0.0), ds(n, 0.0);
    for (const IcoEdge& e : grid.edges) {
        const size_t il = size_t(e.left), ir = size_t(e.right);
        const double vn = dot((planet.velocity[il] + planet.velocity[ir]) * 0.5, e.normal);
        const double swept = vn * e.length * dtYears;   // m² swept across dual edge
        const size_t up = swept >= 0.0 ? il : ir;
        const double share = std::min(0.14, std::abs(swept) / grid.area[up]);   // 6 * 0.14 < 1 guarantees strict positivity!
        const double sign = swept >= 0.0 ? 1.0 : -1.0;

        // Buoyant solid cratons compress into 35-58 km continents/orogens; cohesive continents do not diffuse
        // into deep ocean basins unless actively rifting, keeping sharp ocean/continent shelf breaks!
        const size_t dn = swept >= 0.0 ? ir : il;
        const double upHf = planet.felsic[up] / grid.area[up];
        const double dnHf = planet.felsic[dn] / grid.area[dn];
        const double dnThick = (planet.felsic[dn] + planet.sediment[dn]) / grid.area[dn];
        const double jam = std::clamp(1.0 - (dnThick - 38000.0) / 26000.0, 0.04, 1.0);
        // Anti-diffusive continental cohesion: prevent 1st-order upwind from smearing thick cratons thinly over abyssal plains.
        const double cohesion = (upHf > 14000.0 && dnHf < 6000.0 && planet.divergence[up] < 1.5e-8f) ? 0.18 : 1.0;

        const double fluxF = sign * share * jam * cohesion * planet.felsic[up];
        const double fluxB = sign * share * planet.basalt[up];
        const double fluxS = sign * share * jam * planet.sediment[up];
        df[il] -= fluxF, df[ir] += fluxF;
        db[il] -= fluxB, db[ir] += fluxB;
        ds[il] -= fluxS, ds[ir] += fluxS;
    }

    for (size_t i = 0; i < n; ++i) {
        planet.felsic[i] = std::max(0.0, planet.felsic[i] + df[i]);
        planet.basalt[i] = std::max(0.0, planet.basalt[i] + db[i]);
        planet.sediment[i] = std::max(0.0, planet.sediment[i] + ds[i]);
    }

    // 1b. Seafloor spreading (rifting): where mantle upwelling tears open a spreading ridge (div > 0),
    //     rising basalt pushes overlying felsic crust laterally onto the diverging flanks, opening clean basaltic ocean basins!
    std::fill(df.begin(), df.end(), 0.0);
    for (size_t i = 0; i < n; ++i) {
        const double div = double(planet.divergence[i]);
        if (div <= 6.0e-9 || planet.felsic[i] <= 0.0) continue;
        const double riftShare = std::min(0.45, div * dtYears * 2.2);
        const uint8_t deg = grid.degree[i];
        double wOut[6]{};
        double wSum = 0.0;
        for (uint8_t k = 0; k < deg; ++k) {
            const IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
            const size_t nb = size_t(grid.neighbors[i][k]);
            const double sign = e.left == int32_t(i) ? 1.0 : -1.0;
            const double vOut = sign * dot(planet.velocity[nb] - planet.velocity[i], e.normal);
            wOut[k] = std::max(0.0, vOut);
            wSum += wOut[k];
        }
        if (wSum <= 1e-12) continue;
        const double moveTotal = planet.felsic[i] * riftShare;
        df[i] -= moveTotal;
        for (uint8_t k = 0; k < deg; ++k) {
            if (wOut[k] > 0.0) df[size_t(grid.neighbors[i][k])] += moveTotal * (wOut[k] / wSum);
        }
    }
    for (size_t i = 0; i < n; ++i) planet.felsic[i] = std::max(0.0, planet.felsic[i] + df[i]);

    // 1c. Conservative anti-diffusive continental shelf sharpening (counteracts 1st-order Eulerian upwind
    //     numerical diffusion so continents keep sharp ~36 km cratons against 0 km basaltic ocean basins!).
    constexpr double CratonThick = 36000.0;
    std::fill(df.begin(), df.end(), 0.0);
    for (const IcoEdge& e : grid.edges) {
        const size_t il = size_t(e.left), ir = size_t(e.right);
        const double fl = planet.felsic[il] / grid.area[il];
        const double fr = planet.felsic[ir] / grid.area[ir];
        // Pull thin transitional veneer (< CratonThick) onto its thicker continental neighbor, strictly conserving mass.
        if (fl == fr) continue;
        const size_t thin = fl < fr ? il : ir;
        const size_t thick = fl < fr ? ir : il;
        const double fThin = planet.felsic[thin] / grid.area[thin];
        const double fThick = planet.felsic[thick] / grid.area[thick];
        if (fThin <= 1.0 || fThick >= CratonThick || fThick - fThin < 150.0) continue;
        const double room = (CratonThick - fThick) * grid.area[thick];
        // Strength peaks across the transitional slope (between 0 and CratonThick), zero inside oceans or thick cratons.
        const double trans = std::clamp(fThin / CratonThick, 0.0, 1.0) * std::clamp(1.0 - fThick / CratonThick, 0.0, 1.0);
        const double move = std::min({planet.felsic[thin] * std::min(0.12, 0.45 * trans), room * 0.14});
        df[thin] -= move;
        df[thick] += move;
    }
    for (size_t i = 0; i < n; ++i) planet.felsic[i] = std::max(0.0, planet.felsic[i] + df[i]);

    const double moltenBase = std::clamp((planet.surfaceKelvin - 920.0) / 550.0, 0.0, 1.0);
    for (size_t i = 0; i < n; ++i) {
        const double area = grid.area[i];
        planet.crustAge[i] += float(dtYears);

        const double div = double(planet.divergence[i]);
        const double hb = planet.basalt[i] / area;
        const double hf = planet.felsic[i] / area;

        // 1. Spreading ridges & mantle upwelling: fresh hot basalt rises from mantle interior reservoir.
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

        // 2. Active subduction trenches (strong convergence): dense basalt (plus thin pelagic sediment)
        //    subducts into the mantle; hydrated partial melting builds focused felsic volcanic arcs & cratons!
        if (div < -8.0e-9 && hb > 1800.0) {
            const double convFactor = std::min(0.65, -div * dtYears * 3.5);
            const double subductVol = std::min(planet.basalt[i] * convFactor, std::max(0.0, (hb - 1500.0) * area));
            planet.basalt[i] -= subductVol;
            planet.ledger.interiorBasalt += subductVol;
            planet.ledger.subducted += subductVol;

            // Thin pelagic sediment on deep oceanic crust is dragged down the trench back into interiorFelsic.
            if (hf < 8000.0 && planet.sediment[i] > 0.0) {
                const double recSed = planet.sediment[i] * convFactor * 0.65;
                planet.sediment[i] -= recSed;
                planet.ledger.interiorFelsic += recSed;
            }

            // Hydrated arc magmatism emplaces new buoyant felsic crust on the overriding flank (higher neighbor or here).
            const double hydration = hasOcean ? 1.0 : 0.12;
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
            const double felsicYield = std::min({subductVol * 0.55 * hydration, room, std::max(0.0, planet.ledger.interiorFelsic)});
            planet.felsic[arcCell] += felsicYield;
            planet.ledger.interiorFelsic -= felsicYield;
            planet.ledger.differentiated += felsicYield;
            if (felsicYield > 0.0) planet.meltTime[arcCell] = float(planet.time);
        }

        // 3. Surface magma share (Hadean magma ocean -> localized active ridges/arcs as Earth cools).
        const double ridgeHeat = std::clamp(div * 2.5e7, 0.0, 0.55) * std::clamp(1.0 - hf / 12000.0, 0.0, 1.0);
        planet.magmaShare[i] = float(std::clamp(std::max(moltenBase, ridgeHeat * (0.3 + 0.7 * planet.mantle.radiogenicHeat)), 0.0, 1.0));

        // 4. Emergent geological basement classification.
        const double hfNow = planet.felsic[i] / area;
        if (planet.magmaShare[i] > 0.65f) planet.basement[i] = Basement::Primordial;
        else if (hfNow < 10000.0) planet.basement[i] = Basement::Oceanic;
        else if (div < -6.0e-10 && hfNow > 28000.0) planet.basement[i] = Basement::Orogen;
        else if ((planet.time - double(planet.meltTime[i])) < 180.0 * Myr) planet.basement[i] = Basement::Arc;
        else planet.basement[i] = Basement::Craton;
    }
}

void runGeologicalStep(SpherePlanet& planet, double dtYears) {
    planet.surfaceKelvin = coolingSurface(planet.time);
    planet.surfaceWater = std::max(0.0, planet.ledger.waterInventory * condensedShare(planet.time));
    const bool hasOcean = planet.surfaceWater > 0.0;

    std::vector<double> blanketing, slabCooling, torque;
    projectFeedbackToMantle(planet, blanketing, slabCooling, torque);
    stepSphereMantle(planet.mantle, blanketing, slabCooling, torque, planet.time, dtYears, hasOcean);
    solveViscoplasticPlates(planet);
    advectAndDifferentiateCrust(planet, dtYears);
    spreadSphereCrust(planet, dtYears);
    updateSphereElevation(planet);
    erodeSphereSurface(planet, dtYears);
    updateSphereElevation(planet);
    planet.time += dtYears;
    planet.surfaceKelvin = coolingSurface(planet.time);
    planet.surfaceWater = std::max(0.0, planet.ledger.waterInventory * condensedShare(planet.time));
    planet.salinity = MatureSalinity * (1.0 - std::exp(-std::max(0.0, planet.time - RainStart) / SalinityTime));
}

} // namespace

bool stepSpherePlanet(SpherePlanet& planet, double dtYears) {
    if (dtYears <= 0.0) return false;
    planet.pendingYears += dtYears;
    // Update continuous planetary rotation & cooling every tick even during 60 Hz real-time play.
    const double liveTime = planet.time + planet.pendingYears;
    const double secondsPerDay = std::max(14400.0, solarDay(deepTimeAt(liveTime).siderealDay));
    planet.mantle.dayHours = secondsPerDay / 3600.0;
    planet.mantle.omega = 2.0 * std::numbers::pi / secondsPerDay;

    if (planet.pendingYears < LiveStepThreshold) return false;
    const double totalDt = planet.pendingYears;
    planet.pendingYears = 0.0;
    const int steps = std::max(1, int(std::ceil(totalDt / StepYears)));
    const double subDt = totalDt / double(steps);
    for (int s = 0; s < steps; ++s) runGeologicalStep(planet, subDt);
    solveSphereSeaLevel(planet);
    finalizeSphereClimate(planet);
    return true;
}

SpherePlanet evolveSpherePlanet(uint64_t seed, double time, int icoLevel, Workers*) {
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
    solveViscoplasticPlates(planet);
    updateSphereElevation(planet);

    if (time > 0.0) {
        const int steps = std::max(1, int(std::ceil(time / StepYears)));
        const double dt = time / double(steps);
        for (int s = 0; s < steps; ++s) {
            runGeologicalStep(planet, dt);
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
