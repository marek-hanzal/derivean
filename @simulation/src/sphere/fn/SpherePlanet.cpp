// Cohesive viscoplastic self-consistent plate tectonics & Marker-in-Cell crust evolution on S² (~370 lines).
// Zero Voronoi plates, zero post-hoc noise: plates, ridges, trenches, continents, mountain chains and
// Wilson cycles emerge purely from spherical mantle convection, planetary rotation Ω(t), yield-stress
// lithosphere (van Heck & Tackley 2008), Lagrangian felsic parcels and finite mass/energy conservation.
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

constexpr double StepYears = 30.0 * Myr;             // geological integration step from Hadean to target age
constexpr double LiveStepThreshold = 1.0e5;          // yr accumulated in live play before full grid step
constexpr double EarthOceanVolume = 1.335e18;        // m³ finite global water inventory
constexpr double TotalFelsicInventory = 9.0e18;      // m³ Earth continental cratons + submerged shelves (~30% land)
constexpr double TotalBasaltInventory = 4.2e19;      // m³ finite mafic crust + upper mantle basalt reservoir
constexpr double RidgeBasaltThick = 6800.0;          // m equilibrium oceanic basalt thickness
constexpr double MaxCrustThick = 52000.0;            // m isostatic Himalayan/Andean mountain ceiling
constexpr double MatureSalinity = 35.0;              // kg/m³
constexpr double SalinityTime = 1.5e9;               // yr
constexpr size_t MaxParcels = 14000;                 // equal-mass Marker-in-Cell parcel budget

// Projects Lagrangian felsic parcels onto the IcoGrid over a resolution-independent ~260 km cratonic footprint
// (exact weights summing to 1.0 guarantee mass conservation to 1e-15 and consistent land fraction across L5/L6).
void depositParcels(SpherePlanet& planet) {
    const IcoGrid& grid = *planet.grid;
    const double coreShare = std::clamp(grid.meanSpacing / 310000.0, 0.30, 0.85);
    const double ringShare = 1.0 - coreShare;
    planet.felsic.assign(size_t(grid.cells), 0.0);
    for (CrustParcel& p : planet.parcels) {
        const TriangleSample tri = locateTriangle(grid, p.dir, p.hint);
        p.hint = tri.v[0];
        const size_t c = size_t(tri.v[0]);
        const uint8_t deg = grid.degree[c];
        const double core = coreShare * p.volume;
        const double ring = (ringShare * p.volume) / double(deg);
        for (int k = 0; k < 3; ++k) planet.felsic[size_t(tri.v[k])] += core * tri.w[k];
        for (uint8_t k = 0; k < deg; ++k) planet.felsic[size_t(grid.neighbors[c][k])] += ring;
    }
}

// Removes eroded felsic volume from parcels in exact algebraic proportion to their footprint deposition.
void applyFelsicErosionToParcels(SpherePlanet& planet, const std::vector<double>& felsicBefore) {
    const IcoGrid& grid = *planet.grid;
    const double coreShare = std::clamp(grid.meanSpacing / 310000.0, 0.30, 0.85);
    const double ringShare = 1.0 - coreShare;
    const size_t n = size_t(grid.cells);
    std::vector<double> keep(n, 1.0);
    for (size_t i = 0; i < n; ++i) {
        if (felsicBefore[i] > 1e-6) keep[i] = std::clamp(planet.felsic[i] / felsicBefore[i], 0.0, 1.0);
    }
    for (CrustParcel& p : planet.parcels) {
        const TriangleSample tri = locateTriangle(grid, p.dir, p.hint);
        p.hint = tri.v[0];
        const size_t c = size_t(tri.v[0]);
        const uint8_t deg = grid.degree[c];
        double factor = coreShare * (tri.w[0] * keep[size_t(tri.v[0])]
                                   + tri.w[1] * keep[size_t(tri.v[1])]
                                   + tri.w[2] * keep[size_t(tri.v[2])]);
        const double ringW = ringShare / double(deg);
        for (uint8_t k = 0; k < deg; ++k) factor += ringW * keep[size_t(grid.neighbors[c][k])];
        p.volume *= factor;
    }
    depositParcels(planet);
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
        thermalEta[i] = 0.4 + 4.5 * cold * cold * thick + 8.0 * craton * cold;
        planet.velocity[i] = basal[i];
        planet.viscosity[i] = float(thermalEta[i]);
    }

    // 6 Picard iterations of strain-rate-dependent effective viscosity η_eff = min(η_T, σ_y / (2 ε̇_II)).
    std::vector<Vec3> nextVel(n);
    for (int iter = 0; iter < 6; ++iter) {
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
            const double plasticEta = yieldStress / (2.0 * epsII * 2.2e7 + 0.06);
            planet.viscosity[i] = float(std::clamp(std::min(thermalEta[i], plasticEta), 0.06, 14.0));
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

// Marker-in-Cell Lagrangian advection of continental crust + Eulerian basalt/sediment transport +
// ridge basalt emplacement + hydrated subduction volcanic-arc felsic differentiation.
void advectAndDifferentiateCrust(SpherePlanet& planet, double dtYears, uint64_t stepIdx) {
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const bool hasOcean = planet.surfaceWater > 0.0;

    // 1. Compute local thickness & tangential thickness gradient for incompressible continental rheology:
    //    buoyant solid cratons (~36-58 km) resist compression into already-thick cratons and extrude
    //    laterally (escape tectonics + gravitational collapse), preventing both needle pileups and smearing!
    std::vector<double> hfGrid(n, 0.0);
    for (size_t i = 0; i < n; ++i) hfGrid[i] = (planet.felsic[i] + planet.sediment[i]) / grid.area[i];

    std::vector<Vec3> gradGrid(n, Vec3{0, 0, 0});
    for (size_t i = 0; i < n; ++i) {
        const Vec3 u = grid.centre[i];
        Vec3 g{0, 0, 0};
        const uint8_t deg = grid.degree[i];
        for (uint8_t k = 0; k < deg; ++k) {
            const size_t nb = size_t(grid.neighbors[i][k]);
            const Vec3 dr = grid.centre[nb] - u;
            const double d2 = std::max(1e-10, dot(dr, dr));
            g = g + dr * ((hfGrid[nb] - hfGrid[i]) / d2);
        }
        gradGrid[i] = (g - u * dot(g, u)) * (1.0 / (double(std::max<uint8_t>(1, deg)) * PlanetRadius));
    }

    // 2. Advect every Lagrangian felsic parcel in 3 CFL-safe substeps with incompressible steric jamming
    //    (cannot compress past ~54 km Himalayan ceiling; deflects laterally along plate margins instead!).
    constexpr int SubSteps = 3;
    const double subDt = dtYears / double(SubSteps);
    const double invR = subDt / PlanetRadius;
    const double maxSubSpeed = 0.45 * grid.meanSpacing / std::max(1.0 * Myr, subDt);

    for (int sub = 0; sub < SubSteps; ++sub) {
        if (sub > 0) {
            depositParcels(planet);
            for (size_t i = 0; i < n; ++i) hfGrid[i] = (planet.felsic[i] + planet.sediment[i]) / grid.area[i];
        }
        for (CrustParcel& p : planet.parcels) {
            const TriangleSample tri = locateTriangle(grid, p.dir, p.hint);
            p.hint = tri.v[0];
            const Vec3 vPlate = planet.velocity[size_t(tri.v[0])] * tri.w[0]
                              + planet.velocity[size_t(tri.v[1])] * tri.w[1]
                              + planet.velocity[size_t(tri.v[2])] * tri.w[2];
            const double hfHere = hfGrid[size_t(tri.v[0])] * tri.w[0]
                                + hfGrid[size_t(tri.v[1])] * tri.w[1]
                                + hfGrid[size_t(tri.v[2])] * tri.w[2];
            const Vec3 grad = gradGrid[size_t(tri.v[0])] * tri.w[0]
                            + gradGrid[size_t(tri.v[1])] * tri.w[1]
                            + gradGrid[size_t(tri.v[2])] * tri.w[2];

            // Project out uphill (compressive) velocity component where crust approaches craton/orogen ceiling,
            // preserving lateral escape tectonics along strike-slip margins + free rifting down-gradient!
            Vec3 v = vPlate;
            const double gLen = length(grad);
            if (gLen > 1e-9 && hfHere > 20000.0) {
                const Vec3 gHat = grad * (1.0 / gLen);
                const double vUp = dot(v, gHat);
                const double stiff = std::clamp((hfHere - 20000.0) / 18000.0, 0.0, 1.0);
                if (vUp > 0.0) v = v - gHat * (vUp * stiff);
                // Gravitational collapse of thickened crust (> 28 km) pushes down-gradient cleanly within CFL limit.
                const double collapse = std::clamp((hfHere - 28000.0) / 12000.0, 0.0, 2.2);
                v = v - gHat * std::min(maxSubSpeed * 0.75, 0.022 * collapse);
            }
            const double sp = length(v);
            if (sp > maxSubSpeed) v = v * (maxSubSpeed / sp);

            const Vec3 cand = normalized(p.dir + v * invR);
            const int32_t nextCell = locateCell(grid, cand, p.hint);
            // Hard steric incompressibility guard: never compress a parcel into a cell already above 46 km!
            if (hfGrid[size_t(nextCell)] > 46000.0 && hfGrid[size_t(nextCell)] > hfHere) continue;
            p.dir = cand;
            p.hint = nextCell;
        }
    }

    // 3. Conservative finite-volume transport of oceanic basalt & surface sediment on IcoGrid.
    std::vector<double> db(n, 0.0), ds(n, 0.0);
    for (const IcoEdge& e : grid.edges) {
        const size_t il = size_t(e.left), ir = size_t(e.right);
        const double vn = dot((planet.velocity[il] + planet.velocity[ir]) * 0.5, e.normal);
        const double swept = vn * e.length * dtYears;
        const size_t up = swept >= 0.0 ? il : ir;
        const size_t dn = swept >= 0.0 ? ir : il;
        const double share = std::min(0.14, std::abs(swept) / grid.area[up]);
        const double sign = swept >= 0.0 ? 1.0 : -1.0;
        const double jam = std::clamp(1.0 - (hfGrid[dn] - 38000.0) / 26000.0, 0.05, 1.0);
        const double fluxB = sign * share * planet.basalt[up];
        const double fluxS = sign * share * jam * planet.sediment[up];
        db[il] -= fluxB, db[ir] += fluxB;
        ds[il] -= fluxS, ds[ir] += fluxS;
    }
    for (size_t i = 0; i < n; ++i) {
        planet.basalt[i] = std::max(0.0, planet.basalt[i] + db[i]);
        planet.sediment[i] = std::max(0.0, planet.sediment[i] + ds[i]);
    }

    depositParcels(planet);

    // 4. Ridge basalt emplacement & hydrated subduction volcanic-arc felsic genesis (spawning new parcels!).
    const double moltenBase = std::clamp((planet.surfaceKelvin - 920.0) / 550.0, 0.0, 1.0);
    std::vector<int32_t> cellParcel(n, -1);
    for (int32_t pi = 0; pi < int32_t(planet.parcels.size()); ++pi) {
        const int32_t c = planet.parcels[size_t(pi)].hint;
        if (c >= 0 && c < int32_t(n)) cellParcel[size_t(c)] = pi;
    }

    for (size_t i = 0; i < n; ++i) {
        const double area = grid.area[i];
        planet.crustAge[i] += float(dtYears);

        const double div = double(planet.divergence[i]);
        const double hb = planet.basalt[i] / area;
        const double hf = planet.felsic[i] / area;

        // Spreading ridges & Hadean upwelling: fresh hot basalt rises from mantle interior reservoir.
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

        // Active subduction trenches: dense basalt & pelagic sediment subduct; hydrated arc melting spawns felsic crust!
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
            // Cap per-parcel volume proportionally to cell area so L5 and L6 both stay smooth and spike-free.
            const double arcArea = grid.area[arcCell];
            const double maxParcelVol = std::max((planet.ledger.initialFelsic / double(MaxParcels)) * 2.2, 32000.0 * arcArea);
            const double room = std::max(0.0, (MaxCrustThick - planet.felsic[arcCell] / arcArea) * arcArea);
            const double felsicYield = std::min({subductVol * 0.72 * hydration, room, std::max(0.0, planet.ledger.interiorFelsic)});
            if (felsicYield > 0.0) {
                int32_t target = cellParcel[arcCell];
                if (target >= 0 && planet.parcels[size_t(target)].volume + felsicYield > maxParcelVol) target = -1;
                if (target < 0 && planet.parcels.size() >= MaxParcels) {
                    for (uint8_t k = 0; k < grid.degree[arcCell] && target < 0; ++k) {
                        const int32_t cand = cellParcel[size_t(grid.neighbors[arcCell][k])];
                        if (cand >= 0 && planet.parcels[size_t(cand)].volume + felsicYield <= maxParcelVol) target = cand;
                    }
                }
                if (target >= 0) {
                    planet.parcels[size_t(target)].volume += felsicYield;
                    planet.ledger.interiorFelsic -= felsicYield;
                    planet.ledger.differentiated += felsicYield;
                    planet.meltTime[arcCell] = float(planet.time);
                } else if (planet.parcels.size() < MaxParcels) {
                    const double spawnedVol = std::min(felsicYield, maxParcelVol);
                    // Place new arc magma pulse within the overriding cell's physical footprint.
                    const SurfaceFrame fr = geographicFrame(grid.centre[arcCell]);
                    const double ang = 2.0 * std::numbers::pi * unit(hash(planet.seed ^ 0xa7c5ULL, stepIdx, arcCell, 1));
                    const double rad = 0.45 * grid.radius[arcCell] * std::sqrt(unit(hash(planet.seed ^ 0xa7c5ULL, stepIdx, arcCell, 2))) / PlanetRadius;
                    const Vec3 pos = normalized(grid.centre[arcCell] + (fr.first * std::cos(ang) + fr.second * std::sin(ang)) * rad);
                    cellParcel[arcCell] = int32_t(planet.parcels.size());
                    planet.parcels.push_back({pos, spawnedVol, int32_t(arcCell)});
                    planet.ledger.interiorFelsic -= spawnedVol;
                    planet.ledger.differentiated += spawnedVol;
                    planet.meltTime[arcCell] = float(planet.time);
                }
            }
        }
    }

    depositParcels(planet);

    // 5. Update magma share and emergent basement classification.
    for (size_t i = 0; i < n; ++i) {
        const double area = grid.area[i];
        const double div = double(planet.divergence[i]);
        const double hfNow = planet.felsic[i] / area;
        const double ridgeHeat = std::clamp(div * 2.5e7, 0.0, 0.55) * std::clamp(1.0 - hfNow / 12000.0, 0.0, 1.0);
        planet.magmaShare[i] = float(std::clamp(std::max(moltenBase, ridgeHeat * (0.3 + 0.7 * planet.mantle.radiogenicHeat)), 0.0, 1.0));

        if (planet.magmaShare[i] > 0.65f) planet.basement[i] = Basement::Primordial;
        else if (hfNow < 10000.0) planet.basement[i] = Basement::Oceanic;
        else if (div < -6.0e-10 && hfNow > 28000.0) planet.basement[i] = Basement::Orogen;
        else if ((planet.time - double(planet.meltTime[i])) < 180.0 * Myr) planet.basement[i] = Basement::Arc;
        else planet.basement[i] = Basement::Craton;
    }
}

void runGeologicalStep(SpherePlanet& planet, double dtYears, uint64_t stepIdx, bool runErosion) {
    planet.surfaceKelvin = coolingSurface(planet.time);
    planet.surfaceWater = std::max(0.0, planet.ledger.waterInventory * condensedShare(planet.time));
    const bool hasOcean = planet.surfaceWater > 0.0;

    std::vector<double> blanketing, slabCooling, torque;
    projectFeedbackToMantle(planet, blanketing, slabCooling, torque);
    stepSphereMantle(planet.mantle, blanketing, slabCooling, torque, planet.time, dtYears, hasOcean);
    solveViscoplasticPlates(planet);
    advectAndDifferentiateCrust(planet, dtYears, stepIdx);
    updateSphereElevation(planet);
    if (runErosion && hasOcean) {
        const std::vector<double> felsicBefore = planet.felsic;
        erodeSphereSurface(planet, dtYears * 3.0);
        applyFelsicErosionToParcels(planet, felsicBefore);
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
    const uint64_t baseStep = uint64_t(planet.time / StepYears);
    for (int s = 0; s < steps; ++s) runGeologicalStep(planet, subDt, baseStep + uint64_t(s), (s % 3) == 0);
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

    // Primordial molten Earth (t = 0): zero felsic parcels, uniform thin primordial mafic skin,
    // all finite felsic potential still undifferentiated inside the hot convecting magma mantle!
    planet.mantle = makeSphereMantle(seed, 0.0, 21);
    planet.parcels.reserve(MaxParcels);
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
    for (size_t i = 0; i < n; ++i) planet.basalt[i] = 4500.0 * grid.area[i];
    double surfaceBasalt = 0.0;
    for (size_t i = 0; i < n; ++i) surfaceBasalt += planet.basalt[i];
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
            runGeologicalStep(planet, dt, uint64_t(s), (s % 3) == 0);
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
