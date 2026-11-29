// Cohesive parallel rasterization of Lagrangian rigid plates, jigsaw rift coastlines, segmented
// cordilleras, collision sutures, mid-ocean ridges & volcanic island arcs onto IcoGrid (~460 lines).
#include "sphere/fn/SphereTectonics.hpp"
#include "core/fn/Exact.hpp"

#include "core/fn/Hash.hpp"
#include "core/fn/Noise.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/fn/MagmaComposition.hpp"
#include "sphere/fn/PlanetEvolution.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/SpherePlates.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double BaseCratonFelsic = 17500.0;   // m equilibrium low craton platform (+6.8 km mafic base -> Earth-like +50..+450 m plains!)
constexpr double MaxOrogenFelsic = 64000.0;    // m Himalayan/Andean peak crust ceiling (~+6.8..+7.5 km peaks)
constexpr double RidgeBasaltThick = 6800.0;    // m equilibrium oceanic basalt thickness

// Rotated 2-octave 3D ridged fold noise in [0, 1] for organic non-axis-aligned mountain chains.
double ridgedFold3(uint64_t seed, Vec3 u, double freq) {
    Vec3 u2 = u;
    rotateNoise3(u2.x, u2.y, u2.z);
    const double n1 = 1.0 - std::abs(gradientNoise3(seed, u.x * freq, u.y * freq, u.z * freq));
    const double n2 = 1.0 - std::abs(gradientNoise3(seed ^ 0x51ed27ULL, u2.x * freq * 2.03, u2.y * freq * 2.03, u2.z * freq * 2.03));
    return std::clamp(0.65 * n1 * n1 + 0.35 * n2 * n2, 0.0, 1.0);
}

} // namespace

void rasterizeTectonicsToPlanet(SpherePlanet& planet, Workers* workers) {
    const IcoGrid& grid = *planet.grid;
    const int nCells = grid.cells;
    const size_t n = size_t(nCells);
    const bool hasOcean = planet.surfaceWater > 0.0;
    const double moltenBase = std::clamp((planet.surfaceKelvin - 920.0) / 550.0, 0.0, 1.0);

    // Pre-tectonic Hadean (magma ocean, or stagnant-lid primordial mafic crust under hot ocean):
    // Zero felsic continents; once quenched lithosphere thickens under liquid water, hot mantle plumes
    // erupt mafic basaltic plateaus/shields while strictly conserving the finite basalt budget.
    if (!planet.tectonics.nucleated || !hasOcean) {
        const double shieldMaturity = hasOcean
            ? std::clamp(planet.state.lithosphereM / CriticalSubductionLithosphereM, 0.0, 1.0)
            : 0.0;
        double basaltSum = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const MantleSample ms = sampleMantleAt(planet.mantle, grid.centre[i]);
            planet.mantleTemp[i] = float(ms.temp);
            planet.velocity[i] = ms.velocity;
            planet.divergence[i] = float(ms.divergence);
            planet.strainRate[i] = float(std::abs(ms.divergence) + std::abs(ms.vorticity));
            planet.viscosity[i] = 1.0f;
            const double melt = primordialMeltFraction(planet.surfaceKelvin, ms.temp);
            planet.magmaShare[i] = float(melt);
            if (melt > 0.35) planet.meltTime[i] = float(planet.time);
            planet.basement[i] = Basement::Primordial;
            planet.felsic[i] = 0.0;
            // Mafic hotspot plateaus grow over hottest mantle plumes (ms.temp > 25 K) once crust quenches.
            const double plume = shieldMaturity * std::clamp((ms.temp - 25.0) / 140.0, 0.0, 1.0)
                               * (1.0 - std::clamp(melt, 0.0, 1.0));
            const double hb = 4500.0 + 11500.0 * plume * plume;
            planet.basalt[i] = hb * grid.area[i];
            basaltSum += planet.basalt[i] + (planet.basaltSediment.empty() ? 0.0 : planet.basaltSediment[i]);
        }
        if (basaltSum > planet.ledger.initialBasalt) {
            const double sedB = basaltSum - [&]() {
                double s = 0.0;
                for (size_t i = 0; i < n; ++i) s += planet.basalt[i];
                return s;
            }();
            const double availBed = std::max(0.0, planet.ledger.initialBasalt - sedB);
            const double curBed = basaltSum - sedB;
            const double scale = curBed > 0.0 ? std::min(1.0, availBed / curBed) : 0.0;
            basaltSum = sedB;
            for (size_t i = 0; i < n; ++i) {
                planet.basalt[i] *= scale;
                basaltSum += planet.basalt[i];
            }
        }
        planet.ledger.interiorBasalt = std::max(0.0, planet.ledger.initialBasalt - basaltSum);
        double sedF = 0.0;
        if (!planet.sediment.empty()) {
            for (size_t i = 0; i < n; ++i) sedF += planet.sediment[i];
        }
        planet.ledger.interiorFelsic = std::max(0.0, planet.ledger.initialFelsic - sedF);
        return;
    }

    const SphereTectonics& tec = planet.tectonics;
    const size_t nBlocks = tec.blocks.size();
    std::vector<Vec3> worldCenter(nBlocks);
    std::vector<double> cosBound(nBlocks);
    for (size_t b = 0; b < nBlocks; ++b) {
        worldCenter[b] = mulMat(tec.blocks[b].rot, tec.blocks[b].restCenter);
        cosBound[b] = exact::cos(std::min(std::numbers::pi, tec.blocks[b].restBoundRad));
    }
    const std::vector<GlobalPlate> globalPlates = buildGlobalPlates(planet);

    // Differentiation maturity comes directly from integrated hydrated-subduction felsic extraction.
    const double diffMaturity = std::clamp(planet.state.felsicMaturity, 0.08, 1.0);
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
            double div = ms.divergence * 0.05;
            double strain = 1e-10;
            double ageYr = 95.0 * Myr;
            Basement base = Basement::Oceanic;
            const PlateBoundarySample pb = sampleGlobalPlate(planet, globalPlates, u);
            Vec3 vel = (pb.plateA >= 0 && size_t(pb.plateA) < globalPlates.size())
                ? cross(globalPlates[size_t(pb.plateA)].omega, u) * PlanetRadius
                : (ms.velocity * 0.55);

            if (bestB >= 0 && bestSd > -0.14) {
                const CrustBlock& blk = tec.blocks[size_t(bestB)];
                vel = cross(blk.omega, u) * PlanetRadius;

                // Whenever bestSd >= 0.092, bestSd + coastalFault >= 0.046 unconditionally (|coastalFault| <= 0.045),
                // so landMask == 1.0 identically and we can skip the two finite-difference coastline-normal probes.
                double landMask = 1.0;
                if (bestSd < 0.092) {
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

                    // Smooth continental shelf width transition (zero jump at leadSpeed == 0.004) and L6-Nyquist-safe
                    // coastal & craton shield frequencies (fine jaggedness belongs in continuous SphereRelief).
                    const double shelfWidth = 0.084 - 0.062 * smoothstep(-0.002, 0.012, leadSpeed);
                    const double coastalFault = 0.042 * fractalNoise3(relSeed ^ 0x3333ULL, bestU0.x * 8.8, bestU0.y * 8.8, bestU0.z * 8.8, 2, 0.56);
                    landMask = smoothstep(-shelfWidth, 0.046, bestSd + coastalFault);
                }
                // Earth-like bimodal continental hypsometry: ~55-60% broad low plains (+20..+450 m ASL)
                // alternating with localized craton shields & worn highlands (+500..+1500 m).
                const double inland = smoothstep(0.025, 0.28, bestSd);
                const double shieldRaw = fractalNoise3(relSeed, bestU0.x * 5.2, bestU0.y * 5.2, bestU0.z * 5.2, 3, 0.54);
                const double shieldHigh = exact::pow(std::max(0.0, shieldRaw + 0.04), 1.55);
                const double cratonRelief = 0.90 + 0.05 * inland + 0.055 * shieldRaw + 0.58 * shieldHigh * (0.35 + 0.65 * inland);
                const double basin = evalBlockBasin(blk, bestU0);
                hf = BaseCratonFelsic * landMask * cratonRelief - basin * 14000.0 * smoothstep(0.0, 0.035, bestSd);
                hf = std::max(0.0, hf);

                if (bestSd > -0.004) {
                    base = Basement::Craton;
                    ageYr = 1.6e9;
                }

                // 1b. Ancient worn craton weld hills (Appalachians / Urals foothills — segmented along strike).
                const double oldSuture = evalBlockSuture(blk, bestU0);
                if (oldSuture > 0.005 && bestSd > 0.015) {
                    const double sFold = ridgedFold3(foldSeed ^ 0x3a5cULL, bestU0, 6.2);
                    hf += 5200.0 * oldSuture * smoothstep(0.015, 0.045, bestSd) * (0.30 + 0.70 * sFold);
                }

                // 2. Direct, C¹-continuous & organically segmented cause-and-effect from global plate boundary `pb`!
                //    Along-strike width, offset and en-echelon massif modulation break constant-width "railroad
                //    tracks" into realistic Alpine/Andean massifs, passes, rift grabens and restraining-bend ridges,
                //    with signed distance across `pb.margin == 0` so there is ZERO fault-line cliff.
                if (pb.plateA >= 0 && pb.margin < 0.26) {
                    const double fold = ridgedFold3(foldSeed, u, 6.6)
                                      * (0.48 + 0.52 * ridgedFold3(foldSeed ^ 0x6162ULL, u, 11.2));
                    const double strikeEnv = smoothstep(0.14, 0.84,
                        0.5 + 0.5 * gradientNoise3(foldSeed ^ 0x9999ULL, u.x * 5.2, u.y * 5.2, u.z * 5.2));
                    const double strikeEnv2 = smoothstep(0.20, 0.85,
                        0.5 + 0.5 * gradientNoise3(foldSeed ^ 0x999aULL, u.x * 6.8 + 2.1, u.y * 6.8 - 1.4, u.z * 6.8 + 0.9));
                    const double widthMod = 0.74 + 0.52 * (0.5 + 0.5 * gradientNoise3(foldSeed ^ 0x999bULL, u.x * 4.3, u.y * 4.3, u.z * 4.3));
                    const double offsetShift = 0.014 * gradientNoise3(foldSeed ^ 0x999cULL, u.x * 5.6, u.y * 5.6, u.z * 5.6);
                    const double sSigned = pb.overriding ? pb.margin : -pb.margin;

                    // Continuous overlapping kinematic weights (zero step cliffs at |pb.kind| == 0.15!).
                    const double convW = smoothstep(-0.04, -0.62, pb.kind);
                    const double divW = smoothstep(0.04, 0.62, pb.kind);
                    const double shearW = smoothstep(0.34, 0.0, std::abs(pb.kind));

                    if (convW > 0.002) {
                        const double c1 = 0.024 + offsetShift;
                        const double w1 = 0.028 * widthMod;
                        const double spine1 = exact::exp(-exact::pow((sSigned - c1) / w1, 2.0)) * (0.12 + 0.88 * strikeEnv);
                        const double c2 = 0.066 + offsetShift * 1.15;
                        const double w2 = 0.032 * widthMod;
                        const double spine2 = exact::exp(-exact::pow((sSigned - c2) / w2, 2.0)) * (0.08 + 0.92 * strikeEnv2);
                        // Smooth union (no C⁰ parallel groove from `max(spine1, spine2)`).
                        const double belt = std::clamp(spine1 + 0.62 * spine2 * (1.0 - 0.55 * spine1), 0.0, 1.15);
                        const double uplift = 43000.0 * convW * belt * (0.20 + 0.80 * fold);
                        // Subduction foreland trench & coastal trough on the subducting flank (`sSigned < 0.01`).
                        const double foreTrough = exact::exp(-exact::pow((sSigned + 0.014 - offsetShift * 0.5) / (0.020 * widthMod), 2.0))
                            * (0.35 + 0.65 * strikeEnv);
                        // Localized Tibetan/Altiplano high plateaus (never an unmodulated concentric ribbon!).
                        const double platPatch = smoothstep(0.38, 0.78,
                            0.5 + 0.5 * gradientNoise3(foldSeed ^ 0x999dULL, u.x * 3.8, u.y * 3.8, u.z * 3.8));
                        const double plateau = 8200.0 * convW * platPatch
                            * exact::exp(-exact::pow((sSigned - (0.095 + offsetShift)) / (0.044 * widthMod), 2.0));
                        hf = std::clamp(hf + uplift + plateau - 12500.0 * convW * foreTrough, 0.0, MaxOrogenFelsic);
                        if (uplift > 5500.0) base = Basement::Orogen;
                        div = std::min(div, -8.5e-8 * convW * std::max(foreTrough, exact::exp(-exact::pow(pb.margin / (0.024 * widthMod), 2.0))));
                        strain = std::max(strain, 9.0e-8 * convW * std::max(belt, foreTrough));
                    }
                    if (divW > 0.002) {
                        // Deep East-African / Red-Sea style continental rift graben (carves sub-sea rift valleys!)
                        // framed by steep upturned rift-shoulder escarpments.
                        const double riftEnv = 0.30 + 0.70 * strikeEnv;
                        const double trough = exact::exp(-exact::pow((pb.margin - offsetShift * 0.4) / (0.024 * widthMod), 2.0)) * riftEnv;
                        const double shOff = (pb.overriding ? 0.045 : 0.039) + offsetShift * 0.7;
                        const double shoulder = exact::exp(-exact::pow((pb.margin - shOff) / (0.025 * widthMod), 2.0))
                            * (0.20 + 0.80 * strikeEnv2);
                        hf = std::max(0.0, hf - 18500.0 * divW * trough + 15000.0 * divW * shoulder * (0.28 + 0.72 * fold));
                        if (shoulder * divW > 0.38) base = Basement::Orogen;
                        div = std::max(div, 8.5e-8 * divW * trough);
                        strain = std::max(strain, 8.0e-8 * divW * std::max(trough, shoulder));
                    }
                    if (shearW > 0.002) {
                        // Transform shear zone: releasing bends carve deep Dead-Sea-style sub-sea pull-apart basins
                        // while restraining bends push up steep transpressional ridges along strike!
                        const double bendSign = gradientNoise3(foldSeed ^ 0x999eULL, u.x * 6.4, u.y * 6.4, u.z * 6.4);
                        const double fault = exact::exp(-exact::pow(pb.margin / (0.023 * widthMod), 2.0));
                        const double ridgeSide = exact::exp(-exact::pow((pb.margin - (0.029 + offsetShift * 0.5)) / (0.024 * widthMod), 2.0));
                        const double sag = std::max(0.0, -bendSign + 0.12) * 13500.0 * fault;
                        const double transp = std::max(0.0, bendSign + 0.22) * 11000.0 * ridgeSide * (0.25 + 0.75 * fold);
                        hf = std::max(0.0, hf - shearW * sag + shearW * transp);
                        if (sag * shearW > 3200.0) div = std::max(div, 4.5e-8 * shearW * fault);
                        strain = std::max(strain, 9.0e-8 * shearW * fault);
                    }
                }

                // 3. Continent-Continent Collision Suture peaked along `seamDist` (zero flat overlap slab!).
                if (secondB >= 0 && secondSd > -0.028 && bestSd > -0.028) {
                    const double seamDist = std::abs(bestSd - secondSd);
                    const double overlap = smoothstep(-0.024, 0.022, std::min(bestSd, secondSd));
                    const double seamW = 0.026 + 0.014 * (0.5 + 0.5 * gradientNoise3(foldSeed ^ 0x7778ULL, u.x * 4.6, u.y * 4.6, u.z * 4.6));
                    const double seamEnv = exact::exp(-exact::pow(seamDist / seamW, 2.0))
                        * (0.22 + 0.78 * smoothstep(0.15, 0.85, 0.5 + 0.5 * gradientNoise3(foldSeed ^ 0x7779ULL, u.x * 5.8, u.y * 5.8, u.z * 5.8)));
                    const double fold = ridgedFold3(foldSeed ^ 0x7777ULL, u, 6.6)
                                      * (0.50 + 0.50 * ridgedFold3(foldSeed ^ 0x8888ULL, u, 11.2));
                    const double suture = 34000.0 * overlap * seamEnv * (0.28 + 0.72 * fold);
                    hf = std::min(MaxOrogenFelsic, hf + suture);
                    if (overlap * seamEnv > 0.18) {
                        base = Basement::Orogen;
                        div = std::min(div, -8.0e-8 * overlap * seamEnv);
                        strain = std::max(strain, 9.5e-8 * overlap * seamEnv);
                    }
                }
            }

            // 4. Open Ocean: Single unified Mid-Ocean Ridge system (from globalPlates) + Trenches + Volcanic Arcs + Hotspots!
            if (hf < 14000.0) {
                ageYr = std::clamp((115.0 - 0.35 * ms.temp) * Myr, 12.0 * Myr, 180.0 * Myr);

                if (pb.plateA >= 0) {
                    const double convW = smoothstep(-0.04, -0.58, pb.kind);
                    const double divW = smoothstep(0.04, 0.58, pb.kind);
                    const double sSigned = pb.overriding ? pb.margin : -pb.margin;
                    const double widthMod = 0.78 + 0.44 * (0.5 + 0.5 * gradientNoise3(foldSeed ^ 0x4a51ULL, u.x * 4.5, u.y * 4.5, u.z * 4.5));

                    if (divW > 0.002 && pb.margin < 0.90) {
                        const double spreadAge = std::clamp((pb.margin * PlanetRadius) / 0.020, 1.0 * Myr, 180.0 * Myr);
                        ageYr = std::min(ageYr, mix(ageYr, spreadAge, divW));
                        if (pb.margin < 0.055) {
                            const double rf = exact::exp(-exact::pow(pb.margin / (0.024 * widthMod), 2.0)) * divW;
                            div = std::max(div, 7.0e-8 * rf);
                            strain = std::max(strain, 6.0e-8 * rf);
                            if (ms.temp > 28.0) {
                                const double iceland = smoothstep(28.0, 75.0, ms.temp) * rf;
                                const double cone = smoothstep(0.32, 0.72, 0.5 + 0.5 * gradientNoise3(foldSeed ^ 0x1ce1ULL, u.x * 14.0, u.y * 14.0, u.z * 14.0));
                                hb = std::max(hb, RidgeBasaltThick + 21000.0 * iceland * cone);
                                hf = std::max(hf, 17500.0 * iceland * cone);
                                if (iceland * cone > 0.35) base = Basement::Arc;
                            }
                        }
                    }
                    if (convW > 0.002) {
                        const double trenchMod = 0.45 + 0.55 * smoothstep(0.15, 0.85,
                            0.5 + 0.5 * gradientNoise3(foldSeed ^ 0x4a52ULL, u.x * 5.8, u.y * 5.8, u.z * 5.8));
                        if (pb.margin < 0.065) {
                            const double cf = exact::exp(-exact::pow(pb.margin / (0.022 * widthMod), 2.0)) * convW * trenchMod;
                            div = std::min(div, -8.0e-8 * cf);
                            strain = std::max(strain, 8.5e-8 * cf);
                        }
                        // Continuous signed-distance volcanic island arc on overriding oceanic plate (zero hard clip at 0.016!).
                        if (sSigned > -0.02 && sSigned < 0.11) {
                            const double arcBelt = exact::exp(-exact::pow((sSigned - 0.044) / (0.020 * widthMod), 2.0)) * convW;
                            const double beads = smoothstep(0.30, 0.72, 0.5 + 0.5 * gradientNoise3(foldSeed ^ 0x4a50ULL, u.x * 16.0, u.y * 16.0, u.z * 16.0));
                            const double island = arcBelt * beads;
                            if (island > 0.01) {
                                hb = std::max(hb, RidgeBasaltThick + 19500.0 * island);
                                hf = std::max(hf, 24500.0 * island);
                                if (island > 0.25) {
                                    base = Basement::Arc;
                                    ageYr = std::min(ageYr, 16.0 * Myr);
                                }
                            }
                        }
                    }
                }

                // Intraplate mantle-plume hotspot volcanic trails (Hawaii / Galapagos / Azores);
                // beads kept below L6 Nyquist (freq = 16).
                for (const OceanicArc& arc : tec.arcs) {
                    if (!arc.isHotspot) continue;
                    const double dc = exact::acos(std::clamp(dot(u, arc.center), -1.0, 1.0));
                    if (dc > arc.lengthRad * 0.72 + arc.widthRad * 2.5) continue;
                    const Vec3 perp = cross(arc.center, arc.dir);
                    const double along = dot(u - arc.center, arc.dir);
                    const double across = dot(u - arc.center, perp);
                    const double halfL = arc.lengthRad * 0.5;
                    if (std::abs(along) > halfL) continue;
                    const double normAlong = along / halfL;
                    const double curvedAcross = across - arc.curvature * (normAlong * normAlong - 0.33) * halfL;
                    const double crossMask = exact::exp(-0.5 * exact::pow(curvedAcross / std::max(0.022, arc.widthRad), 2.0));
                    const double endMask = 1.0 - normAlong * normAlong;
                    const double beads = 0.5 + 0.5 * gradientNoise3(arc.arcSeed, u.x * 16.0, u.y * 16.0, u.z * 16.0);
                    const double islandMask = smoothstep(0.24, 0.66, beads) * crossMask * std::sqrt(std::max(0.0, endMask));
                    if (islandMask > 0.01) {
                        const double addB = 23000.0 * arc.strength * islandMask;
                        const double addF = 22500.0 * arc.strength * islandMask;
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

    // Strictly close the finite felsic & basalt planetary mass ledger (budgetError < 1e-13 exact) while
    // preserving existing eroded bedrock depletion and deposited sediment across remappings (DREV-035).
    double rawFelsicVol = 0.0, rawBasaltVol = 0.0;
    for (size_t i = 0; i < n; ++i) {
        rawFelsicVol += hfRaw[i] * grid.area[i];
        rawBasaltVol += hbRaw[i] * grid.area[i];
    }
    const double targetFelsic = std::min(planet.ledger.initialFelsic, rawFelsicVol);
    const double fScale = rawFelsicVol > 1.0 ? targetFelsic / rawFelsicVol : 0.0;
    const double targetBasalt = std::min(planet.ledger.initialBasalt * 0.85, rawBasaltVol);
    const double bScale = rawBasaltVol > 1.0 ? targetBasalt / rawBasaltVol : 0.0;

    std::vector<double> newTectF(n), newTectB(n);
    for (size_t i = 0; i < n; ++i) {
        newTectF[i] = hfRaw[i] * grid.area[i] * fScale;
        newTectB[i] = hbRaw[i] * grid.area[i] * bScale;
    }

    if (planet.tectonicFelsic.size() != n || planet.tectonicBasalt.size() != n) {
        planet.sediment.assign(n, 0.0);
        planet.basaltSediment.assign(n, 0.0);
        planet.felsic = newTectF;
        planet.basalt = newTectB;
        planet.tectonicFelsic = std::move(newTectF);
        planet.tectonicBasalt = std::move(newTectB);
    } else {
        double maxDiff = 0.0;
        for (size_t i = 0; i < n; ++i) {
            maxDiff = std::max(maxDiff, std::abs(newTectF[i] - planet.tectonicFelsic[i]));
            maxDiff = std::max(maxDiff, std::abs(newTectB[i] - planet.tectonicBasalt[i]));
        }
        if (maxDiff > 0.0) {
            double posF = 0.0, posB = 0.0;
            for (size_t i = 0; i < n; ++i) {
                const double dF = newTectF[i] - planet.tectonicFelsic[i];
                if (dF < 0.0) {
                    const double cut = -dF;
                    const double fromFels = std::min(planet.felsic[i], cut);
                    planet.felsic[i] -= fromFels;
                    const double fromSed = std::min(planet.sediment[i], cut - fromFels);
                    planet.sediment[i] -= fromSed;
                } else {
                    posF += dF;
                }
                const double dB = newTectB[i] - planet.tectonicBasalt[i];
                if (dB < 0.0) {
                    const double fromBasalt = std::min(planet.basalt[i], -dB);
                    planet.basalt[i] -= fromBasalt;
                    planet.basaltSediment[i] = std::max(0.0, planet.basaltSediment[i] + dB + fromBasalt);
                } else {
                    posB += dB;
                }
            }
            double curF = 0.0, curB = 0.0;
            for (size_t i = 0; i < n; ++i) {
                curF += planet.felsic[i] + planet.sediment[i];
                curB += planet.basalt[i] + planet.basaltSediment[i];
            }
            const double availF = std::max(0.0, planet.ledger.initialFelsic - curF);
            const double addScaleF = posF > 0.0 ? std::min(1.0, availF / posF) : 0.0;
            const double availB = std::max(0.0, planet.ledger.initialBasalt - curB);
            const double addScaleB = posB > 0.0 ? std::min(1.0, availB / posB) : 0.0;
            for (size_t i = 0; i < n; ++i) {
                const double dF = newTectF[i] - planet.tectonicFelsic[i];
                if (dF > 0.0) planet.felsic[i] += dF * addScaleF;
                const double dB = newTectB[i] - planet.tectonicBasalt[i];
                if (dB > 0.0) planet.basalt[i] += dB * addScaleB;
            }
            planet.tectonicFelsic = std::move(newTectF);
            planet.tectonicBasalt = std::move(newTectB);
        }
    }

    double placedF = 0.0, placedB = 0.0;
    for (size_t i = 0; i < n; ++i) {
        placedF += planet.felsic[i] + planet.sediment[i];
        placedB += planet.basalt[i] + planet.basaltSediment[i];
    }
    planet.ledger.interiorFelsic = std::max(0.0, planet.ledger.initialFelsic - placedF);
    planet.ledger.interiorBasalt = std::max(0.0, planet.ledger.initialBasalt - placedB);
    planet.ledger.differentiated = placedF;
    planet.ledger.erupted = placedB;
}

} // namespace derivean::sim
