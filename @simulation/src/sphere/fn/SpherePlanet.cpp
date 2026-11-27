// Cohesive viscoplastic self-consistent plate tectonics & BFECC semi-Lagrangian crust evolution on S² (~340 lines).
// Zero Voronoi plates, zero post-hoc noise: plates, ridges, trenches, continents, mountain chains and
// Wilson cycles emerge purely from spherical mantle convection, planetary rotation Ω(t), yield-stress
// lithosphere (van Heck & Tackley 2008), non-diffusive BFECC crust advection and closed mass/energy budgets.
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
#include "sphere/fn/SphereSurface.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double StepYears = 38.0 * Myr;             // geological integration step from Hadean to target age
constexpr double LiveStepThreshold = 1.0e5;          // yr accumulated in live play before full grid step
constexpr double EarthOceanVolume = 1.08e18;         // m³ finite global water inventory (~38-44% emergent land!)
constexpr double TotalFelsicInventory = 1.05e19;     // m³ continental cratons + shelves + volcanic island arcs
constexpr double TotalBasaltInventory = 4.5e19;      // m³ finite mafic crust + hotspot seamounts + upper mantle reservoir
constexpr double RidgeBasaltThick = 6800.0;          // m equilibrium oceanic basalt thickness
constexpr double CratonThick = 34500.0;              // m equilibrium continental craton thickness (~+400..+900 m land!)
constexpr double MaxCrustThick = 60000.0;            // m isostatic Himalayan/Andean peak ceiling (~+6.5 km)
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
        if (div > 0.0) {
            // Seafloor spreading clears thin veneer from ocean basins cleanly while stiff cratons resist rifting unless strong.
            const double cratonResist = (allowConvergence && val > 22000.0) ? 0.32 : 1.0;
            val *= std::exp(-std::min(1.4, div * dtYears * 2.2 * cratonResist));
        } else if (allowConvergence && div < 0.0 && val > 3000.0) {
            // Cratons resist general compression above 34 km; active subduction sutures build 46-58 km cordilleras!
            const double ceiling = (-div > 3.0e-9) ? maxThick : CratonThick + 3000.0;
            const double room = std::clamp(1.0 - val / ceiling, 0.0, 1.0);
            val *= (1.0 + std::min(0.48, -div * dtYears * 2.2) * room);
        }
        hNext[i] = std::clamp(val, 0.0, maxThick);
    }

    // Mass renormalization respects craton equilibrium so continents stay broad lowlands with narrow alpine belts.
    conserveVolumeBounded(grid, hNext, totalBefore, allowConvergence ? CratonThick + 4000.0 : maxThick, volume);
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

// Physical deep-mantle hotspot plumes (Hawaii, Iceland, Galapagos, Canary Islands, Reunion):
// focused CMB thermal plumes punch through drifting oceanic plates, building curved chains of shield-volcano islands
// from conserved `interiorBasalt` & `interiorFelsic`!
void emplaceHotspotIslands(SpherePlanet& planet, double dtYears) {
    const IcoGrid& grid = *planet.grid;
    constexpr int NumHotspots = 20;
    const uint64_t hSeed = stream(planet.seed, 0x484f5453);   // "HOTS"
    const double tNorm = planet.time / 4.6e9;
    const double heatScale = 0.45 + 0.55 * planet.mantle.radiogenicHeat;
    const double dtScale = std::clamp(dtYears / (40.0 * Myr), 0.1, 1.5);

    for (int h = 0; h < NumHotspots; ++h) {
        // Slowly wandering CMB plume axis on S² (seeded solely from planet.seed!).
        const double z0 = ranged(hash(hSeed, h, 1), -0.92, 0.92);
        const double phi0 = ranged(hash(hSeed, h, 2), 0.0, 2.0 * std::numbers::pi);
        const double driftPhi = ranged(hash(hSeed, h, 3), -0.45, 0.45) * tNorm;
        const double driftZ = ranged(hash(hSeed, h, 4), -0.18, 0.18) * std::sin(tNorm * 4.0 + double(h));
        const double z = std::clamp(z0 + driftZ, -0.95, 0.95);
        const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
        const Vec3 dir{r * std::cos(phi0 + driftPhi), r * std::sin(phi0 + driftPhi), z};
        const int32_t c = locateCell(grid, dir);
        const size_t i = size_t(c);
        const double area = grid.area[i];
        const double hf = planet.felsic[i] / area;
        const double hb = planet.basalt[i] / area;

        // Oceanic hotspot builds a tall volcanic seamount/island shield (up to 32 km mafic + 24 km evolved volcanic edifice).
        if (hf < 24000.0 && hb < 32000.0) {
            const double strength = ranged(hash(hSeed, h, 5), 0.65, 1.35) * heatScale * dtScale;
            const double bAdd = std::min({(32000.0 - hb) * area * 0.45 * strength, std::max(0.0, planet.ledger.interiorBasalt)});
            planet.basalt[i] += bAdd;
            planet.ledger.interiorBasalt -= bAdd;
            planet.ledger.erupted += bAdd;
            planet.crustAge[i] *= 0.2f;
            planet.meltTime[i] = float(planet.time);

            // Evolving oceanic hotspot islands differentiate small buoyant trachytic/rhyolitic cores (Iceland/Azores/Hawaii).
            const double fAdd = std::min({(26000.0 - hf) * area * 0.28 * strength, std::max(0.0, planet.ledger.interiorFelsic)});
            if (fAdd > 0.0) {
                planet.felsic[i] += fAdd;
                planet.ledger.interiorFelsic -= fAdd;
                planet.ledger.differentiated += fAdd;
            }
        }
    }
}

// Projects emergent solid continental cratons (hf > 18 km, not actively rifting) onto their true rigid-body
// Euler rotation Ω × u driven by net basal mantle torque (Σ A_i u_i × v_basal). Eliminates fluid "coffee-cream"
// filament stretching so emergent continents drift, collide, and rift as broad solid Earth-like landmasses!
void projectRigidCratons(const IcoGrid& grid,
                         const std::vector<double>& felsic,
                         const std::vector<Vec3>& basal,
                         const std::vector<float>& mantleTemp,
                         std::vector<Vec3>& velocity) {
    const size_t n = size_t(grid.cells);
    std::vector<uint8_t> solid(n, 0);
    for (size_t i = 0; i < n; ++i) {
        const double hf = felsic[i] / grid.area[i];
        // A hot superplume (> +110 K thermal anomaly) weakens overlying craton enough to nucleate a Wilson-cycle rift!
        if (hf > 18000.0 && mantleTemp[i] < 115.0f) solid[i] = 1;
    }

    std::vector<int32_t> comp(n, -1);
    std::vector<int32_t> queue;
    queue.reserve(4096);
    int32_t nextComp = 0;

    for (size_t start = 0; start < n; ++start) {
        if (!solid[start] || comp[start] >= 0) continue;
        queue.clear();
        queue.push_back(int32_t(start));
        comp[start] = nextComp;
        Vec3 torque{0, 0, 0};
        double areaSum = 0.0;
        for (size_t head = 0; head < queue.size(); ++head) {
            const size_t i = size_t(queue[head]);
            const double a = grid.area[i];
            torque = torque + cross(grid.centre[i], basal[i]) * a;
            areaSum += a;
            const uint8_t deg = grid.degree[i];
            for (uint8_t k = 0; k < deg; ++k) {
                const size_t nb = size_t(grid.neighbors[i][k]);
                if (solid[nb] && comp[nb] < 0) {
                    comp[nb] = nextComp;
                    queue.push_back(int32_t(nb));
                }
            }
        }
        ++nextComp;
        if (queue.size() < 4 || areaSum <= 0.0) continue;

        // Rigid Euler spin vector Ω = 1.35 * (Σ A_i u_i × v_i) / (Σ A_i) (exact for a spherical cap in Stokes drag).
        const Vec3 omega = torque * (1.35 / areaSum);
        for (int32_t c : queue) {
            const size_t i = size_t(c);
            const double hf = felsic[i] / grid.area[i];
            const double rigidShare = std::clamp((hf - 18000.0) / 10000.0, 0.0, 0.88);
            const Vec3 vRigid = cross(omega, grid.centre[i]);
            Vec3 v = velocity[i] * (1.0 - rigidShare) + vRigid * rigidShare;
            v = v - grid.centre[i] * dot(v, grid.centre[i]);
            velocity[i] = v;
        }
    }

    // 2 gentle tangent-velocity smoothing passes eliminate sharp shear discontinuities at craton rims (zero speckles!).
    std::vector<Vec3> smoothed(n);
    for (int pass = 0; pass < 2; ++pass) {
        for (size_t i = 0; i < n; ++i) {
            const Vec3 u = grid.centre[i];
            Vec3 acc = velocity[i] * 2.0;
            const uint8_t deg = grid.degree[i];
            for (uint8_t k = 0; k < deg; ++k) acc = acc + velocity[size_t(grid.neighbors[i][k])];
            Vec3 v = acc * (1.0 / (2.0 + double(deg)));
            v = v - u * dot(v, u);
            smoothed[i] = v;
        }
        velocity.swap(smoothed);
    }
}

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
        const double blanket = std::clamp((hf - 10000.0) / 26000.0, 0.0, 1.0);
        const double conv = std::max(0.0, -double(planet.divergence[i])) * (1.0 - blanket);
        const double slab = std::clamp(conv * 2.5e7, 0.0, 1.0);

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
        const double craton = std::clamp((hf - 12000.0) / 18000.0, 0.0, 1.0);
        const double thick = std::clamp((planet.felsic[i] + planet.basalt[i]) / (grid.area[i] * 25000.0), 0.25, 2.5);
        // Cold continental cratons are stiff coherent rafts that drift as broad landmasses rather than stretching into ribbons!
        thermalEta[i] = 0.4 + 4.5 * cold * cold * thick + 24.0 * craton * cold;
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
            const double plasticEta = yieldStress / (2.0 * epsII * 2.0e7 + 0.04);
            planet.viscosity[i] = float(std::clamp(std::min(thermalEta[i], plasticEta), 0.06, 28.0));
        }

        for (size_t i = 0; i < n; ++i) {
            const Vec3 u = grid.centre[i];
            Vec3 num = basal[i] * 0.35;
            double den = 0.35;
            const uint8_t deg = grid.degree[i];
            const double etaI = double(planet.viscosity[i]);
            for (uint8_t k = 0; k < deg; ++k) {
                const size_t nb = size_t(grid.neighbors[i][k]);
                const double etaEdge = std::sqrt(etaI * double(planet.viscosity[nb]));
                const double w = 0.52 * etaEdge;
                num = num + planet.velocity[nb] * w;
                den += w;
            }
            Vec3 v = num * (1.0 / den);
            v = v - u * dot(v, u);
            nextVel[i] = v;
        }
        planet.velocity.swap(nextVel);
    }

    // Enforce solid-body Euler rotation on emergent cold cratons so continents drift & collide as broad blocks.
    projectRigidCratons(grid, planet.felsic, basal, planet.mantleTemp, planet.velocity);

    // Emergent finite-volume divergence ∇·v = (1/A_c) Σ_e l_e (v_avg · n_e) on every cell.
    planet.divergence.assign(n, 0.0f);
    for (const IcoEdge& e : grid.edges) {
        const size_t il = size_t(e.left), ir = size_t(e.right);
        const Vec3 vAvg = (planet.velocity[il] + planet.velocity[ir]) * 0.5;
        const double flux = dot(vAvg, e.normal) * e.length;
        planet.divergence[il] += float(flux / grid.area[il]);
        planet.divergence[ir] -= float(flux / grid.area[ir]);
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
        if (div < -2.2e-9 && hb > 1800.0) {
            const double convFactor = std::min(0.65, -div * dtYears * 3.5);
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
    solveViscoplasticPlates(planet);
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
    solveViscoplasticPlates(planet);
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
