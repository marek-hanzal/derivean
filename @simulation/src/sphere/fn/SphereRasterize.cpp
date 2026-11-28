// Cohesive parallel rasterization of Lagrangian rigid plates, jigsaw rift coastlines, leading-edge
// cordilleras, collision sutures, mid-ocean ridges & volcanic island arcs onto IcoGrid (~322 lines).
#include "sphere/fn/SphereTectonics.hpp"

#include "core/fn/Hash.hpp"
#include "core/fn/Noise.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/fn/SphereMantle.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double BaseCratonFelsic = 21600.0;   // m equilibrium craton felsic (+6.8 km mafic base -> lush green lowlands +550..+950 m!)
constexpr double MaxOrogenFelsic = 54000.0;    // m Himalayan/Andean peak crust ceiling (~+6.8 km peaks)
constexpr double RidgeBasaltThick = 6800.0;    // m equilibrium oceanic basalt thickness

// 3D ridged fold noise in [0, 1] for crisp linear mountain chains (Andes, Himalayas, Alps).
double ridgedFold3(uint64_t seed, Vec3 u, double freq) {
    const double n1 = 1.0 - std::abs(gradientNoise3(seed, u.x * freq, u.y * freq, u.z * freq));
    const double n2 = 1.0 - std::abs(gradientNoise3(seed ^ 0x51ed27ULL, u.x * freq * 2.1, u.y * freq * 2.1, u.z * freq * 2.1));
    return std::clamp(0.65 * n1 * n1 + 0.35 * n2 * n2, 0.0, 1.0);
}

struct RidgeSeg {
    Vec3 a, b;
    double halfSpread;   // angular half-separation between the two rifted continents (rad)
};

// Shortest angular distance on S² from unit point `u` to geodesic segment (a, b) (continuous smooth Mid-Ocean Ridge!).
double distToSegment(Vec3 u, Vec3 a, Vec3 b) {
    const Vec3 ab = b - a;
    const double ab2 = dot(ab, ab);
    const double t = ab2 > 1e-12 ? std::clamp(dot(u - a, ab) / ab2, 0.0, 1.0) : 0.0;
    const Vec3 p = normalized(a + ab * t);
    return std::acos(std::clamp(dot(u, p), -1.0, 1.0));
}

// Precomputes continuous world-space mid-ocean ridge polylines mirroring the exact centerline of drifted jigsaw siblings!
std::vector<RidgeSeg> buildWorldRidgeSegments(const SphereTectonics& tec) {
    std::vector<RidgeSeg> segs;
    for (const RiftSeam& seam : tec.seams) {
        if (seam.blockA < 0 || seam.blockB < 0
            || size_t(seam.blockA) >= tec.blocks.size()
            || size_t(seam.blockB) >= tec.blocks.size()) continue;
        const CrustBlock& bA = tec.blocks[size_t(seam.blockA)];
        const CrustBlock& bB = tec.blocks[size_t(seam.blockB)];
        const RiftCut& c = seam.cut;
        constexpr int Steps = 48;
        bool hasPrev = false;
        Vec3 prevMid{};
        double prevHalf = 0.0;
        for (int s = 0; s <= Steps; ++s) {
            const double phi = -std::numbers::pi + (2.0 * std::numbers::pi) * double(s) / double(Steps);
            const Vec3 base = normalized(c.north * std::cos(phi) + c.east * std::sin(phi));
            const double d0 = evalRiftSignedDist(c, base);
            const Vec3 p0 = normalized(base - c.axis * d0);
            if (std::acos(std::clamp(dot(p0, seam.spanCenter), -1.0, 1.0)) > seam.spanRadius) {
                hasPrev = false;
                continue;
            }
            const Vec3 pA = mulMat(bA.rot, p0);
            const Vec3 pB = mulMat(bB.rot, p0);
            const double sep = std::acos(std::clamp(dot(pA, pB), -1.0, 1.0));
            const Vec3 midSum = pA + pB;
            if (sep < 0.015 || sep > 2.4 || length(midSum) < 1e-6) {
                hasPrev = false;
                continue;
            }
            const Vec3 mid = normalized(midSum);
            if (hasPrev && dot(prevMid, mid) > std::cos(0.35)) {
                segs.push_back({prevMid, mid, 0.5 * (prevHalf + 0.5 * sep)});
            }
            prevMid = mid;
            prevHalf = 0.5 * sep;
            hasPrev = true;
        }
    }
    return segs;
}

} // namespace

void rasterizeTectonicsToPlanet(SpherePlanet& planet, Workers* workers) {
    const IcoGrid& grid = *planet.grid;
    const int nCells = grid.cells;
    const size_t n = size_t(nCells);
    const bool hasOcean = planet.surfaceWater > 0.0;
    const double moltenBase = std::clamp((planet.surfaceKelvin - 920.0) / 550.0, 0.0, 1.0);

    // Molten Hadean (before ocean condensation / craton nucleation): pure glowing magma ocean + convecting mantle.
    if (!planet.tectonics.nucleated || !hasOcean) {
        for (size_t i = 0; i < n; ++i) {
            const MantleSample ms = sampleMantleAt(planet.mantle, grid.centre[i]);
            planet.mantleTemp[i] = float(ms.temp);
            planet.velocity[i] = ms.velocity;
            planet.divergence[i] = float(ms.divergence);
            planet.strainRate[i] = float(std::abs(ms.divergence) + std::abs(ms.vorticity));
            planet.viscosity[i] = 1.0f;
            planet.magmaShare[i] = float(std::clamp(moltenBase + 0.15, 0.0, 1.0));
            planet.meltTime[i] = float(planet.time);
            planet.basement[i] = Basement::Primordial;
            planet.felsic[i] = 0.0;
        }
        return;
    }

    const SphereTectonics& tec = planet.tectonics;
    const size_t nBlocks = tec.blocks.size();
    std::vector<Vec3> worldCenter(nBlocks);
    std::vector<double> cosBound(nBlocks);
    for (size_t b = 0; b < nBlocks; ++b) {
        worldCenter[b] = mulMat(tec.blocks[b].rot, tec.blocks[b].restCenter);
        cosBound[b] = std::cos(std::min(std::numbers::pi, tec.blocks[b].restBoundRad));
    }
    const std::vector<RidgeSeg> ridgeSegs = buildWorldRidgeSegments(tec);

    // Differentiation maturity grows smoothly from 0 at ocean condensation (0.28 Ga) to 1.0 by ~1.5 Ga.
    const double diffMaturity = std::clamp((planet.time - 2.6e8) / 1.25e9, 0.08, 1.0);
    const uint64_t foldSeed = stream(planet.seed, 0x464f4c44);   // "FOLD"
    const uint64_t relSeed = stream(planet.seed, 0x52454c46);    // "RELF"

    std::vector<double> hfRaw(n, 0.0), hbRaw(n, RidgeBasaltThick);

    const auto body = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const Vec3 u = grid.centre[i];
            const MantleSample ms = sampleMantleAt(planet.mantle, u);
            planet.mantleTemp[i] = float(ms.temp);

            // 1. Evaluate rigid continental blocks covering `u` (track primary + secondary for collision sutures!).
            int bestB = -1, secondB = -1;
            double bestSd = -10.0, secondSd = -10.0;
            Vec3 bestU0{};
            for (size_t b = 0; b < nBlocks; ++b) {
                if (dot(u, worldCenter[b]) < cosBound[b]) continue;
                const Vec3 u0 = mulMatT(tec.blocks[b].rot, u);
                const double sd = evalBlockSignedDist(tec.blocks[b], u0);
                if (sd > bestSd) {
                    secondB = bestB; secondSd = bestSd;
                    bestB = int(b); bestSd = sd; bestU0 = u0;
                } else if (sd > secondSd) {
                    secondB = int(b); secondSd = sd;
                }
            }

            double hf = 0.0;
            double hb = RidgeBasaltThick;
            double div = ms.divergence * 0.25;
            double strain = 1e-10;
            double ageYr = 95.0 * Myr;
            Basement base = Basement::Oceanic;
            Vec3 vel = ms.velocity * 0.55;

            if (bestB >= 0 && bestSd > -0.068) {
                const CrustBlock& blk = tec.blocks[size_t(bestB)];
                vel = cross(blk.omega, u) * PlanetRadius;

                // Estimate outward coastline normal in world frame via 2 orthogonal tangent probes in rest frame.
                const Vec3 ref = std::abs(bestU0.z) < 0.9 ? Vec3{0.0, 0.0, 1.0} : Vec3{1.0, 0.0, 0.0};
                const Vec3 t1 = normalized(cross(ref, bestU0));
                const Vec3 t2 = cross(bestU0, t1);
                constexpr double Eps = 0.0045;
                const double g1 = (evalBlockSignedDist(blk, normalized(bestU0 + t1 * Eps)) - bestSd) / Eps;
                const double g2 = (evalBlockSignedDist(blk, normalized(bestU0 + t2 * Eps)) - bestSd) / Eps;
                Vec3 nInRest = t1 * g1 + t2 * g2;
                const Vec3 nOutWorld = length(nInRest) > 1e-6 ? normalized(mulMat(blk.rot, -nInRest)) : Vec3{};
                const double leadSpeed = dot(vel, nOutWorld);   // >0 leading subduction coast, <0 trailing passive coast!

                // Continental shelf & coast transition + shallow flooded coastal lowland undulation
                // (creates ragged fjords, peninsulas, shallow turquoise shelves & coastal archipelagos like Europe/Canada!).
                const double shelfWidth = (leadSpeed > 0.004) ? 0.026 : 0.072;
                const double coastalFault = 0.044 * fractalNoise3(relSeed ^ 0x3333ULL, bestU0.x * 11.5, bestU0.y * 11.5, bestU0.z * 11.5, 5, 0.58);
                const double landMask = smoothstep(-shelfWidth, 0.046, bestSd + coastalFault);
                // Natural craton topography: lush coastal plains (+100..+500 m) rising gently to rolling interior shields (+600..+1400 m).
                const double inlandRise = 0.84 + 0.24 * smoothstep(0.0, 0.22, bestSd);
                const double cratonRelief = inlandRise + 0.24 * fractalNoise3(relSeed, bestU0.x * 6.5, bestU0.y * 6.5, bestU0.z * 6.5, 5, 0.54);
                const double basin = evalBlockBasin(blk, bestU0);
                // Genuine inland seas & epicontinental basins (Mediterranean / Black Sea / Baltic / Hudson Bay!)
                // dip cleanly below sea level inside continental cratons with realistic shallow turquoise margins.
                hf = BaseCratonFelsic * landMask * cratonRelief - basin * 17200.0 * smoothstep(0.0, 0.035, bestSd);
                hf = std::max(0.0, hf);

                if (bestSd > -0.004) {
                    base = Basement::Craton;
                    ageYr = 1.6e9;
                }

                // 2. Active leading-edge subduction cordillera (Andes / Rockies!) + deep offshore Peru-Chile trench!
                if (leadSpeed > 0.0035) {
                    const double leadFactor = std::clamp((leadSpeed - 0.0035) / 0.017, 0.0, 1.0);
                    if (bestSd > -0.005 && bestSd < 0.095) {
                        // Sharp coastal cordillera ridge peaking ~160 km inland behind the leading coast!
                        const double belt = std::exp(-std::pow((bestSd - 0.026) / 0.032, 2.0));
                        const double fold = ridgedFold3(foldSeed, bestU0, 11.0) * (0.45 + 0.55 * ridgedFold3(foldSeed ^ 0x6162ULL, bestU0, 24.0));
                        const double uplift = 28500.0 * leadFactor * belt * (0.28 + 0.72 * fold);
                        hf += uplift;
                        if (uplift > 6500.0) base = Basement::Orogen;
                        div = -4.5e-8 * leadFactor * belt;
                        strain = 6.0e-8 * leadFactor * belt;
                    } else if (bestSd <= -0.005 && bestSd > -0.062) {
                        // Deep oceanic subduction trench parallel to leading coast!
                        const double trenchBelt = std::exp(-std::pow((bestSd + 0.026) / 0.017, 2.0));
                        div = -6.5e-8 * leadFactor * trenchBelt;
                        strain = 8.0e-8 * leadFactor * trenchBelt;
                    }
                }

                // 3. Continent-Continent Collision Suture (Himalayas / Alps / Urals!):
                // where two drifting blocks overlap/dock, fold crust up to 48-54 km alpine peaks right on the seam!
                if (secondB >= 0 && secondSd > -0.022 && bestSd > -0.022) {
                    const double overlap = smoothstep(-0.022, 0.028, std::min(bestSd, secondSd));
                    const double fold = ridgedFold3(foldSeed ^ 0x7777ULL, u, 11.0) * (0.45 + 0.55 * ridgedFold3(foldSeed ^ 0x8888ULL, u, 24.0));
                    const double suture = 32000.0 * overlap * (0.30 + 0.70 * fold);
                    hf = std::min(MaxOrogenFelsic, hf + suture);
                    if (overlap > 0.25) {
                        base = Basement::Orogen;
                        div = -7.0e-8 * overlap;
                        strain = 9.0e-8 * overlap;
                    }
                }
            }

            // 4. Open Ocean: Continuous Mid-Ocean Ridges (Parsons-Sclater bathymetry) + Volcanic Island Arcs + Hotspots!
            if (hf < 14000.0) {
                double minRidgeD = 10.0;
                double matchedHalfSep = 0.3;
                for (const RidgeSeg& seg : ridgeSegs) {
                    const double d = distToSegment(u, seg.a, seg.b);
                    if (d < minRidgeD) {
                        minRidgeD = d;
                        matchedHalfSep = seg.halfSpread;
                    }
                }
                if (minRidgeD < 1.5) {
                    const double spreadRate = 0.020;   // m/yr half-spreading rate
                    ageYr = std::clamp((minRidgeD * PlanetRadius) / spreadRate, 1.0 * Myr, 180.0 * Myr);
                    if (minRidgeD < 0.026 && minRidgeD < matchedHalfSep + 0.03) {
                        const double ridgeFactor = 1.0 - minRidgeD / 0.026;
                        div = std::max(div, 5.0e-8 * ridgeFactor);
                        strain = std::max(strain, 5.0e-8 * ridgeFactor);
                    }
                } else {
                    // Older outer ocean basin modulated gently by mantle upwelling/downwelling age.
                    ageYr = std::clamp((115.0 - 0.35 * ms.temp) * Myr, 12.0 * Myr, 180.0 * Myr);
                }

                // Segmented curved volcanic island arcs (Japan / Indonesia / Aleutians) & hotspot chains (Hawaii!).
                for (const OceanicArc& arc : tec.arcs) {
                    const double dc = std::acos(std::clamp(dot(u, arc.center), -1.0, 1.0));
                    if (dc > arc.lengthRad * 0.72 + arc.widthRad * 2.5) continue;
                    const Vec3 perp = cross(arc.center, arc.dir);
                    const double along = dot(u - arc.center, arc.dir);
                    const double across = dot(u - arc.center, perp);
                    const double halfL = arc.lengthRad * 0.5;
                    if (std::abs(along) > halfL) continue;
                    const double normAlong = along / halfL;   // [-1..1]
                    const double curvedAcross = across - arc.curvature * (normAlong * normAlong - 0.33) * halfL;
                    const double crossMask = std::exp(-0.5 * std::pow(curvedAcross / arc.widthRad, 2.0));
                    const double endMask = 1.0 - normAlong * normAlong;
                    // Discrete volcanic cones / islands along the curved arc (New Zealand / Japan / Indonesia / Hawaii!).
                    const double beads = 0.5 + 0.5 * gradientNoise3(arc.arcSeed, u.x * 28.0, u.y * 28.0, u.z * 28.0);
                    const double islandMask = smoothstep(0.24, 0.66, beads) * crossMask * std::sqrt(std::max(0.0, endMask));
                    if (islandMask > 0.02) {
                        const double addB = (arc.isHotspot ? 23000.0 : 19500.0) * arc.strength * islandMask;
                        const double addF = (arc.isHotspot ? 22500.0 : 28000.0) * arc.strength * islandMask;
                        hb = std::max(hb, RidgeBasaltThick + addB);
                        hf = std::max(hf, addF);
                        if (islandMask > 0.28) {
                            base = Basement::Arc;
                            ageYr = std::min(ageYr, 18.0 * Myr);
                        }
                    }
                }
            }

            hfRaw[i] = std::clamp(hf * diffMaturity, 0.0, MaxOrogenFelsic);
            hbRaw[i] = std::clamp(hb, 2500.0, 32000.0);
            planet.crustAge[i] = float(ageYr);
            planet.meltTime[i] = float(std::max(0.0, planet.time - ageYr));
            planet.velocity[i] = vel - u * dot(vel, u);
            planet.divergence[i] = float(div);
            planet.strainRate[i] = float(strain);
            planet.viscosity[i] = (strain > 1.5e-8) ? 2.0f : 400.0f;
            planet.magmaShare[i] = float(moltenBase);
            planet.basement[i] = base;
        }
    };

    if (workers && nCells >= 4096) workers->parallelFor(nCells, body, 4096);
    else body(0, nCells);

    // Recycle prior Eulerian sediment back into the finite felsic budget before re-projecting drifted plates
    // (prevents stranded ocean deltas and runaway felsic depletion across repeated live `stepSpherePlanet` calls).
    planet.sediment.assign(n, 0.0);

    // Strictly close the finite felsic & basalt planetary mass ledger (budgetError < 1e-13 exact).
    double rawFelsicVol = 0.0, rawBasaltVol = 0.0;
    for (size_t i = 0; i < n; ++i) {
        rawFelsicVol += hfRaw[i] * grid.area[i];
        rawBasaltVol += hbRaw[i] * grid.area[i];
    }
    const double targetFelsic = std::min(planet.ledger.initialFelsic, rawFelsicVol);
    const double fScale = rawFelsicVol > 1.0 ? targetFelsic / rawFelsicVol : 0.0;
    const double targetBasalt = std::min(planet.ledger.initialBasalt * 0.85, rawBasaltVol);
    const double bScale = rawBasaltVol > 1.0 ? targetBasalt / rawBasaltVol : 0.0;

    double placedF = 0.0, placedB = 0.0;
    for (size_t i = 0; i < n; ++i) {
        planet.felsic[i] = hfRaw[i] * grid.area[i] * fScale;
        planet.basalt[i] = hbRaw[i] * grid.area[i] * bScale;
        placedF += planet.felsic[i];
        placedB += planet.basalt[i];
    }
    planet.ledger.interiorFelsic = std::max(0.0, planet.ledger.initialFelsic - placedF);
    planet.ledger.interiorBasalt = std::max(0.0, planet.ledger.initialBasalt - placedB);
    planet.ledger.differentiated = placedF;
    planet.ledger.erupted = placedB;
}

} // namespace derivean::sim
