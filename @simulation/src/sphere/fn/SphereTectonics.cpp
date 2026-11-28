// Cohesive Lagrangian brittle-plate & terrane-accretion tectonics on S² (~562 lines; SO(3) & SDF math in SphereShape.cpp).
// Zero Voronoi plates: molten Hadean cools into ocean basins and Archean craton shields assembled on
// mantle downwellings; thermal blanketing propagates jagged brittle rifts, cracking supercontinents
// into rigid SO(3) Euler-pole plates whose coastlines match across opening oceans, build cordilleras
// and collision sutures, and spawn volcanic island arcs & mantle-plume hotspot trails.
#include "sphere/fn/SphereTectonics.hpp"

#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Hash.hpp"
#include "geometry/constant/Sphere.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/fn/SphereMantle.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double GoldenAngle = 2.39996322972865332;
constexpr double MaxPlateOmega = 0.044 / PlanetRadius;   // ~4.4 cm/yr Earth plate speed ceiling

// Recomputes rest-frame centroid, tight bounding cap radius and sphere area fraction via Fibonacci sampling.
void refreshBlockBounds(CrustBlock& b) {
    constexpr int Samples = 640;
    Vec3 sum{};
    int inside = 0;
    std::vector<Vec3> pts;
    pts.reserve(128);
    for (int i = 0; i < Samples; ++i) {
        const Vec3 u0 = fibonacciDir(i, Samples);
        if (evalBlockSignedDist(b, u0) > -0.025) {
            sum = sum + u0;
            pts.push_back(u0);
            if (evalBlockSignedDist(b, u0) > 0.0) ++inside;
        }
    }
    b.areaFrac = double(inside) / double(Samples);
    if (pts.empty() || length(sum) < 1e-9) {
        b.restBoundRad = 0.0;
        return;
    }
    b.restCenter = normalized(sum);
    double maxAng = 0.0;
    for (const Vec3& p : pts) {
        const double ang = std::acos(std::clamp(dot(b.restCenter, p), -1.0, 1.0));
        if (ang > maxAng) maxAng = ang;
    }
    // Margin covers shelf + cordillera + offshore trench (~0.14 rad ~ 890 km).
    b.restBoundRad = std::min(std::numbers::pi, maxAng + 0.14);
}

// Nucleates Archean/Proterozoic supercontinent + 1 outlying proto-continent on mantle downwellings.
void nucleateSupercontinent(SpherePlanet& planet) {
    SphereTectonics& tec = planet.tectonics;
    tec.nucleated = true;
    const uint64_t s = stream(planet.seed, 0x50414e47);   // "PANG"

    // Find coldest primary Archean mantle downwelling on S² as the supercontinent assembly locus.
    Vec3 primaryCenter{1.0, 0.0, 0.0};
    double minTemp = 1e9;
    for (int i = 0; i < 256; ++i) {
        const Vec3 u = fibonacciDir(i, 256);
        const double t = sampleMantleAt(planet.mantle, u).temp;
        if (t < minTemp) minTemp = t, primaryCenter = u;
    }
    Vec3 n0, e0;
    tangentBasis(primaryCenter, n0, e0);

    // 1. Primary Pangaea-like supercontinent (~42% of S²): 18 accreted angular craton shields + 6 inland sea basins.
    CrustBlock pangaea;
    pangaea.id = 0;
    pangaea.formedTime = planet.time;
    for (int k = 0; k < 18; ++k) {
        const double ring = (k < 5) ? ranged(hash(s, k, 1), 0.05, 0.40)
                          : (k < 12) ? ranged(hash(s, k, 1), 0.36, 0.84)
                          : ranged(hash(s, k, 1), 0.66, 1.12);
        const double az = (double(k) * GoldenAngle) + ranged(hash(s, k, 2), -0.35, 0.35);
        // Stretch supercontinent asymmetrically (like real C-shaped Pangaea wrapping a Tethys gulf!).
        const double stretch = 1.0 + 0.34 * std::cos(az * 2.0 + ranged(hash(s, 99, 1), 0.0, 6.28));
        const double ang = std::min(1.36, ring * stretch);
        const Vec3 dir = normalized(primaryCenter * std::cos(ang) + (n0 * std::cos(az) + e0 * std::sin(az)) * std::sin(ang));
        Vec3 ln, le;
        tangentBasis(dir, ln, le);
        const double rotA = ranged(hash(s, k, 3), 0.0, std::numbers::pi);
        CratonLobe lobe;
        lobe.center = dir;
        lobe.majorAxis = normalized(ln * std::cos(rotA) + le * std::sin(rotA));
        lobe.radius = ranged(hash(s, k, 4), 0.28, 0.47);
        lobe.aspect = ranged(hash(s, k, 5), 1.15, 1.80);
        lobe.height = ranged(hash(s, k, 6), 0.85, 1.15);
        lobe.lobeSeed = hash(s, k, 7);
        pangaea.lobes.push_back(lobe);
    }
    // 6 irregular epicontinental craton sag basins & rifted inland seas (Mediterranean / Black / Baltic / Hudson Bay!).
    for (int k = 0; k < 6; ++k) {
        const double ang = ranged(hash(s, 40 + k, 1), 0.14, 0.85);
        const double az = double(k) * GoldenAngle + ranged(hash(s, 40 + k, 2), -0.4, 0.4);
        const Vec3 dir = normalized(primaryCenter * std::cos(ang) + (n0 * std::cos(az) + e0 * std::sin(az)) * std::sin(ang));
        Vec3 ln, le;
        tangentBasis(dir, ln, le);
        const double rotA = ranged(hash(s, 40 + k, 6), 0.0, std::numbers::pi);
        CratonLobe basin;
        basin.center = dir;
        basin.majorAxis = normalized(ln * std::cos(rotA) + le * std::sin(rotA));
        basin.radius = ranged(hash(s, 40 + k, 3), 0.14, 0.27);
        basin.aspect = ranged(hash(s, 40 + k, 4), 1.35, 2.4);
        basin.lobeSeed = hash(s, 40 + k, 5);
        basin.isBasin = true;
        pangaea.lobes.push_back(basin);
    }
    refreshBlockBounds(pangaea);
    tec.blocks.push_back(std::move(pangaea));

    // 2. Outlying secondary proto-continent (~13% of S², ~115-150° from Pangaea — e.g. ancestral Siberia/Australia).
    Vec3 secCenter = normalized(-primaryCenter * 0.72 + n0 * 0.55 + e0 * 0.42);
    double bestSecT = 1e9;
    for (int i = 0; i < 128; ++i) {
        const Vec3 u = fibonacciDir(i, 128);
        if (dot(u, primaryCenter) > -0.25) continue;
        const double t = sampleMantleAt(planet.mantle, u).temp;
        if (t < bestSecT) bestSecT = t, secCenter = u;
    }
    Vec3 sn, se;
    tangentBasis(secCenter, sn, se);
    CrustBlock outlay;
    outlay.id = 1;
    outlay.formedTime = planet.time;
    for (int k = 0; k < 7; ++k) {
        const double ang = ranged(hash(s, 70 + k, 1), 0.05, 0.46);
        const double az = double(k) * GoldenAngle;
        const Vec3 dir = normalized(secCenter * std::cos(ang) + (sn * std::cos(az) + se * std::sin(az)) * std::sin(ang));
        Vec3 ln, le;
        tangentBasis(dir, ln, le);
        const double rotA = ranged(hash(s, 70 + k, 2), 0.0, std::numbers::pi);
        CratonLobe lobe;
        lobe.center = dir;
        lobe.majorAxis = normalized(ln * std::cos(rotA) + le * std::sin(rotA));
        lobe.radius = ranged(hash(s, 70 + k, 3), 0.22, 0.36);
        lobe.aspect = ranged(hash(s, 70 + k, 4), 1.15, 1.80);
        lobe.height = ranged(hash(s, 70 + k, 5), 0.88, 1.14);
        lobe.lobeSeed = hash(s, 70 + k, 6);
        outlay.lobes.push_back(lobe);
    }
    // 1 inland sea basin inside the secondary proto-continent too.
    {
        CratonLobe basin;
        basin.center = normalized(secCenter * 0.94 + sn * 0.25 + se * 0.22);
        basin.majorAxis = sn;
        basin.radius = ranged(hash(s, 88, 1), 0.13, 0.21);
        basin.aspect = 1.65;
        basin.lobeSeed = hash(s, 88, 2);
        basin.isBasin = true;
        outlay.lobes.push_back(basin);
    }
    refreshBlockBounds(outlay);
    tec.blocks.push_back(std::move(outlay));
    tec.nextRiftTime = 1.45e9;
}

// Cracks `blocks[blockIdx]` along a jagged brittle fracture passing near the hottest underlying mantle plume,
// creating exact jigsaw-matching daughter blocks A & B + recording their shared Mid-Ocean Ridge RiftSeam.
bool crackBlockAlongRift(SpherePlanet& planet, size_t blockIdx, bool marginalMicro) {
    SphereTectonics& tec = planet.tectonics;
    const CrustBlock parent = tec.blocks[blockIdx];
    if (parent.areaFrac < (marginalMicro ? 0.028 : 0.065)) return false;

    const uint64_t rSeed = hash(stream(planet.seed, 0x52494654), uint64_t(tec.blocks.size()), uint64_t(marginalMicro ? 1 : 0));

    // Sample interior points of `parent` to find the hottest thermal-blanketing plume & test fracture planes.
    std::vector<Vec3> insidePts;
    insidePts.reserve(160);
    Vec3 hotPt = parent.restCenter;
    double maxPlumeT = -1e9;
    for (int i = 0; i < 640; ++i) {
        const Vec3 u0 = fibonacciDir(i, 640);
        if (dot(u0, parent.restCenter) < std::cos(parent.restBoundRad)) continue;
        if (evalBlockSignedDist(parent, u0) <= 0.0) continue;
        insidePts.push_back(u0);
        const Vec3 uw = mulMat(parent.rot, u0);
        const double t = sampleMantleAt(planet.mantle, uw).temp;
        if (t > maxPlumeT) maxPlumeT = t, hotPt = u0;
    }
    if (insidePts.size() < 12) return false;

    const double minFrac = marginalMicro ? 0.08 : 0.28;
    const double maxFrac = marginalMicro ? 0.24 : 0.72;
    Vec3 bn, be;
    tangentBasis(parent.restCenter, bn, be);

    RiftCut bestCut{};
    double bestScore = -1e9;
    bool found = false;

    // Test 18 fracture orientations/offsets through the thermally weakened zone; prefer compact chunky continents
    // (rejecting skinny bread-crust planks!) with authentic jagged rock fracture profiles.
    for (int cand = 0; cand < 18; ++cand) {
        const double az = ranged(hash(rSeed, cand, 1), 0.0, std::numbers::pi);
        const Vec3 axis = normalized(bn * std::cos(az) + be * std::sin(az));
        Vec3 cn, ce;
        tangentBasis(axis, cn, ce);

        // Compute angular projection of interior points along `axis` to target either central or marginal split.
        std::vector<double> proj;
        proj.reserve(insidePts.size());
        for (const Vec3& p : insidePts) proj.push_back(std::asin(std::clamp(dot(p, axis), -1.0, 1.0)));
        std::sort(proj.begin(), proj.end());
        const double targetQ = marginalMicro
            ? (cand % 2 == 0 ? ranged(hash(rSeed, cand, 2), 0.12, 0.24) : ranged(hash(rSeed, cand, 2), 0.76, 0.88))
            : ranged(hash(rSeed, cand, 2), 0.32, 0.68);
        const size_t qIdx = std::clamp(size_t(targetQ * double(proj.size())), size_t(1), proj.size() - 1);

        RiftCut cut;
        cut.axis = axis;
        cut.north = cn;
        cut.east = ce;
        cut.offset = proj[qIdx];
        cut.sign = 1.0;
        cut.crackSeed = hash(rSeed, cand, 3);
        cut.bendAmp = marginalMicro ? ranged(hash(rSeed, cand, 4), 0.07, 0.14) : ranged(hash(rSeed, cand, 4), 0.12, 0.22);
        cut.stepAmp = marginalMicro ? ranged(hash(rSeed, cand, 5), 0.025, 0.055) : ranged(hash(rSeed, cand, 5), 0.045, 0.085);
        cut.roughAmp = marginalMicro ? ranged(hash(rSeed, cand, 6), 0.055, 0.095) : ranged(hash(rSeed, cand, 6), 0.075, 0.125);
        cut.riftTime = planet.time;

        int posCount = 0, negCount = 0;
        Vec3 posSum{}, negSum{};
        for (const Vec3& p : insidePts) {
            if (evalRiftSignedDist(cut, p) > 0.0) { ++posCount; posSum = posSum + p; }
            else { ++negCount; negSum = negSum + p; }
        }
        const double frac = double(posCount) / double(insidePts.size());
        const double lo = std::min(frac, 1.0 - frac);
        if (lo < minFrac || lo > maxFrac || posCount < 4 || negCount < 4) continue;

        // Compactness check: compute RMS radius vs equivalent circular radius of BOTH daughters (reject skinny planks!).
        const Vec3 posC = normalized(posSum), negC = normalized(negSum);
        double posR2 = 0.0, negR2 = 0.0;
        for (const Vec3& p : insidePts) {
            if (evalRiftSignedDist(cut, p) > 0.0) {
                const double a = std::acos(std::clamp(dot(p, posC), -1.0, 1.0));
                posR2 += a * a;
            } else {
                const double a = std::acos(std::clamp(dot(p, negC), -1.0, 1.0));
                negR2 += a * a;
            }
        }
        const double areaA = parent.areaFrac * frac;
        const double areaB = parent.areaFrac * (1.0 - frac);
        const double elongA = std::sqrt(posR2 / double(posCount)) / std::max(0.05, std::sqrt(2.0 * areaA));
        const double elongB = std::sqrt(negR2 / double(negCount)) / std::max(0.05, std::sqrt(2.0 * areaB));
        const double maxElong = std::max(elongA, elongB);
        if (maxElong > 1.65) continue;

        // Prefer compact chunky daughters cracked right through the hottest thermal-blanketing plume!
        const double hotDist = std::abs(evalRiftSignedDist(cut, hotPt));
        const double score = 1.6 - maxElong * 1.1 - hotDist * 1.2 - std::abs(lo - (marginalMicro ? 0.17 : 0.44));
        if (score > bestScore) {
            bestScore = score;
            bestCut = cut;
            found = true;
        }
    }
    if (!found) return false;

    CrustBlock childA = parent;
    CrustBlock childB = parent;
    childA.id = parent.id;
    childB.id = int32_t(tec.blocks.size());
    childA.formedTime = planet.time;
    childB.formedTime = planet.time;

    RiftCut cutA = bestCut;
    cutA.sign = 1.0;
    RiftCut cutB = bestCut;
    cutB.sign = -1.0;
    childA.cuts.push_back(cutA);
    childB.cuts.push_back(cutB);
    refreshBlockBounds(childA);
    refreshBlockBounds(childB);
    if (childA.areaFrac < 0.004 || childB.areaFrac < 0.004) return false;

    if (marginalMicro) {
        if (childA.areaFrac < childB.areaFrac) childA.isMicro = true;
        else childB.isMicro = true;
    }

    // Impart physical opposing ridge-push Euler poles perpendicular to the fresh brittle rift!
    const Vec3 wAxis = normalized(mulMat(parent.rot, bestCut.axis));
    const Vec3 wMid = normalized(mulMat(parent.rot, parent.restCenter));
    const Vec3 pushPole = normalized(cross(wMid, wAxis));
    const double speed = marginalMicro
        ? ranged(hash(rSeed, 90, 1), 0.0055, 0.0135)
        : ranged(hash(rSeed, 90, 1), 0.016, 0.030);
    const double dOmega = speed / PlanetRadius;
    childA.omega = parent.omega + pushPole * (dOmega * (childB.areaFrac / std::max(0.01, childA.areaFrac + childB.areaFrac)));
    childB.omega = parent.omega - pushPole * (dOmega * (childA.areaFrac / std::max(0.01, childA.areaFrac + childB.areaFrac)));

    RiftSeam seam;
    seam.blockA = childA.id;
    seam.blockB = childB.id;
    seam.cut = cutA;
    seam.spanCenter = parent.restCenter;
    seam.spanRadius = std::min(1.1, parent.restBoundRad * 0.95);
    seam.openedTime = planet.time;
    tec.seams.push_back(seam);

    tec.blocks[blockIdx] = std::move(childA);
    tec.blocks.push_back(std::move(childB));
    return true;
}

// Populates emergent oceanic volcanic island arcs (Japan/Indonesia/Aleutians) & mantle-plume hotspot trails (Hawaii).
void refreshOceanicArcs(SpherePlanet& planet) {
    SphereTectonics& tec = planet.tectonics;
    tec.arcs.clear();
    const uint64_t aSeed = stream(planet.seed, 0x41524353);   // "ARCS"

    // 1. Curved volcanic island arcs offshore of fast-moving leading continental edges (subduction back-arc chains).
    for (const CrustBlock& b : tec.blocks) {
        if (b.isMicro || b.areaFrac < 0.025) continue;
        const Vec3 wCenter = mulMat(b.rot, b.restCenter);
        const Vec3 vCenter = cross(b.omega, wCenter) * PlanetRadius;
        if (length(vCenter) < 0.007) continue;
        const Vec3 leadDir = normalized(vCenter);
        // Find actual leading edge of block `b` along `leadDir`.
        Vec3 edgePt = wCenter;
        double bestProj = -2.0;
        for (int i = 0; i < 120; ++i) {
            const Vec3 u0 = fibonacciDir(i, 120);
            if (dot(u0, b.restCenter) < std::cos(b.restBoundRad)) continue;
            if (evalBlockSignedDist(b, u0) <= 0.0) continue;
            const Vec3 uw = mulMat(b.rot, u0);
            const double proj = dot(uw, leadDir);
            if (proj > bestProj) bestProj = proj, edgePt = uw;
        }
        const Vec3 arcCenter = normalized(edgePt + leadDir * 0.095);
        Vec3 fallbackN, fallbackE;
        tangentBasis(arcCenter, fallbackN, fallbackE);
        const Vec3 rawTang = cross(arcCenter, leadDir);
        const Vec3 arcTang = length(rawTang) > 1e-6 ? normalized(rawTang) : fallbackN;
        OceanicArc arc;
        arc.center = arcCenter;
        arc.dir = arcTang;
        arc.lengthRad = ranged(hash(aSeed, uint64_t(b.id), 1), 0.18, 0.36);
        arc.curvature = ranged(hash(aSeed, uint64_t(b.id), 2), 0.14, 0.28);
        arc.widthRad = ranged(hash(aSeed, uint64_t(b.id), 3), 0.018, 0.028);
        arc.strength = ranged(hash(aSeed, uint64_t(b.id), 4), 0.85, 1.15);
        arc.arcSeed = hash(aSeed, uint64_t(b.id), 5);
        arc.isHotspot = false;
        tec.arcs.push_back(arc);
    }

    // 2. Mid-ocean subduction island arcs (New Zealand / Tonga / Marianas / Aleutians / Indonesia in open oceans!).
    std::vector<Vec3> midArcPts;
    for (int i = 0; i < 360; ++i) {
        const Vec3 u = fibonacciDir(i, 360);
        const MantleSample ms = sampleMantleAt(planet.mantle, u);
        if (ms.temp > -26.0) continue;   // cold oceanic slab sinking in open ocean!
        bool nearLand = false;
        for (const CrustBlock& b : tec.blocks) {
            const Vec3 wc = mulMat(b.rot, b.restCenter);
            if (dot(u, wc) > std::cos(b.restBoundRad) && evalBlockSignedDist(b, mulMatT(b.rot, u)) > -0.055) {
                nearLand = true;
                break;
            }
        }
        if (nearLand) continue;
        bool tooClose = false;
        for (const Vec3& prev : midArcPts) {
            if (dot(u, prev) > std::cos(0.45)) { tooClose = true; break; }
        }
        if (tooClose) continue;
        midArcPts.push_back(u);
        Vec3 fbN, fbE;
        tangentBasis(u, fbN, fbE);
        const Vec3 vel = length(ms.velocity) > 1e-6 ? normalized(ms.velocity) : fbN;
        const Vec3 rawDir = cross(u, vel);
        OceanicArc arc;
        arc.center = u;
        arc.dir = length(rawDir) > 1e-6 ? normalized(rawDir) : fbE;
        arc.lengthRad = ranged(hash(aSeed, uint64_t(midArcPts.size()), 41), 0.22, 0.44);
        arc.curvature = ranged(hash(aSeed, uint64_t(midArcPts.size()), 42), 0.18, 0.34);
        arc.widthRad = ranged(hash(aSeed, uint64_t(midArcPts.size()), 43), 0.022, 0.036);
        arc.strength = ranged(hash(aSeed, uint64_t(midArcPts.size()), 44), 0.95, 1.25);
        arc.arcSeed = hash(aSeed, uint64_t(midArcPts.size()), 45);
        arc.isHotspot = false;
        tec.arcs.push_back(arc);
        if (midArcPts.size() >= 6) break;
    }

    // 3. Emergent decompression-melting mantle-plume hotspot trails in open oceans (Hawaii / Azores / Polynesia!).
    std::vector<Vec3> plumePts;
    for (int i = 0; i < 420; ++i) {
        const Vec3 u = fibonacciDir(i, 420);
        const MantleSample ms = sampleMantleAt(planet.mantle, u);
        if (ms.temp < 48.0) continue;
        bool underLand = false;
        for (const CrustBlock& b : tec.blocks) {
            const Vec3 wc = mulMat(b.rot, b.restCenter);
            if (dot(u, wc) > std::cos(b.restBoundRad) && evalBlockSignedDist(b, mulMatT(b.rot, u)) > -0.03) {
                underLand = true;
                break;
            }
        }
        if (underLand) continue;
        bool tooClose = false;
        for (const Vec3& prev : plumePts) {
            if (dot(u, prev) > std::cos(0.28)) { tooClose = true; break; }
        }
        if (tooClose) continue;
        plumePts.push_back(u);
        Vec3 fbN, fbE;
        tangentBasis(u, fbN, fbE);
        const Vec3 vel = length(ms.velocity) > 1e-6 ? normalized(ms.velocity) : fbN;
        OceanicArc hs;
        hs.center = u;
        hs.dir = vel;
        hs.lengthRad = ranged(hash(aSeed, uint64_t(plumePts.size()), 21), 0.14, 0.28);
        hs.curvature = ranged(hash(aSeed, uint64_t(plumePts.size()), 22), -0.10, 0.10);
        hs.widthRad = ranged(hash(aSeed, uint64_t(plumePts.size()), 24), 0.016, 0.024);
        hs.strength = std::clamp((ms.temp - 35.0) / 85.0, 0.72, 1.30);
        hs.arcSeed = hash(aSeed, uint64_t(plumePts.size()), 23);
        hs.isHotspot = true;
        tec.arcs.push_back(hs);
        if (plumePts.size() >= 14) break;
    }
}

} // namespace

void projectTectonicFeedbackToMantle(const SpherePlanet& planet,
                                     std::vector<double>& blanketing,
                                     std::vector<double>& slabCooling) {
    const SpectralBasis& b = planet.mantle.basis;
    const IcoGrid& grid = *planet.grid;
    const size_t nGrid = size_t(b.nLat) * size_t(b.nLon);
    blanketing.assign(nGrid, 0.0);
    slabCooling.assign(nGrid, 0.0);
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
        const double blanket = std::clamp((hf - 10000.0) / 18000.0, 0.0, 1.0);
        const double conv = std::max(0.0, -double(planet.divergence[i])) * (1.0 - blanket);
        const double slab = std::clamp(conv * 2.5e7, 0.0, 1.0);
        const double w = grid.area[i];
        blanketing[idx] += w * blanket;
        slabCooling[idx] += w * slab;
        wSum[idx] += w;
    }
    for (size_t k = 0; k < nGrid; ++k) {
        if (wSum[k] > 0.0) {
            const double inv = 1.0 / wSum[k];
            blanketing[k] *= inv;
            slabCooling[k] *= inv;
        }
    }
}

void stepSphereTectonics(SpherePlanet& planet, double dtYears) {
    SphereTectonics& tec = planet.tectonics;
    if (tec.seed == 0) tec.seed = planet.seed;
    if (planet.surfaceWater <= 0.0) return;   // molten Hadean: zero continents yet!

    if (!tec.nucleated) nucleateSupercontinent(planet);

    // 1. Brittle supercontinent breakup & marginal triple-junction rifting driven by thermal blanketing.
    while (planet.time >= tec.nextRiftTime && (tec.majorRiftsDone < 5 || tec.microRiftsDone < 11)) {
        const bool doMajor = (tec.majorRiftsDone < 5) && (planet.time < 3.45e9 || tec.microRiftsDone >= 3);
        if (doMajor) {
            size_t bestIdx = 0;
            double bestArea = 0.0;
            for (size_t i = 0; i < tec.blocks.size(); ++i) {
                if (!tec.blocks[i].isMicro && tec.blocks[i].areaFrac > bestArea) {
                    bestArea = tec.blocks[i].areaFrac;
                    bestIdx = i;
                }
            }
            if (crackBlockAlongRift(planet, bestIdx, false)) ++tec.majorRiftsDone;
            else tec.majorRiftsDone = 5;
            tec.nextRiftTime += 320.0 * Myr;
        } else {
            // Crack a marginal microcontinent / island (Greenland, Madagascar, Britain, New Zealand, Cuba style!).
            const uint64_t pickH = hash(stream(planet.seed, 0x4d494352), uint64_t(tec.microRiftsDone));
            std::vector<size_t> cands;
            for (size_t i = 0; i < tec.blocks.size(); ++i) {
                if (!tec.blocks[i].isMicro && tec.blocks[i].areaFrac > 0.026) cands.push_back(i);
            }
            if (!cands.empty()) {
                const size_t chosen = cands[size_t(pickH % cands.size())];
                crackBlockAlongRift(planet, chosen, true);
            }
            ++tec.microRiftsDone;
            tec.nextRiftTime += 135.0 * Myr;
        }
    }

    // 2. Compute rigid Euler rotation poles from basal mantle convection torque + cooling ridge push.
    const double drag = std::exp(-dtYears / (220.0 * Myr));
    for (CrustBlock& b : tec.blocks) {
        Vec3 torque{};
        int count = 0;
        for (int i = 0; i < 64; ++i) {
            const Vec3 u0 = fibonacciDir(i, 64);
            if (dot(u0, b.restCenter) < std::cos(b.restBoundRad)) continue;
            if (evalBlockSignedDist(b, u0) <= 0.0) continue;
            const Vec3 uw = mulMat(b.rot, u0);
            const Vec3 vm = sampleMantleAt(planet.mantle, uw).velocity;
            torque = torque + cross(uw, vm) * (1.0 / PlanetRadius);
            ++count;
        }
        const Vec3 basalOmega = count > 0 ? (torque * (1.0 / double(count))) : Vec3{};
        const double speedScale = b.isMicro ? 0.45 : 0.92;
        b.omega = b.omega * drag + basalOmega * ((1.0 - drag) * speedScale);
        const double maxOm = b.isMicro ? (MaxPlateOmega * 0.42) : MaxPlateOmega;
        const double sp = length(b.omega);
        if (sp > maxOm) b.omega = b.omega * (maxOm / sp);
    }

    // 3. Continental collision coupling: closing blocks damp approach speed and suture together.
    for (size_t i = 0; i < tec.blocks.size(); ++i) {
        const Vec3 ci = mulMat(tec.blocks[i].rot, tec.blocks[i].restCenter);
        for (size_t j = i + 1; j < tec.blocks.size(); ++j) {
            const Vec3 cj = mulMat(tec.blocks[j].rot, tec.blocks[j].restCenter);
            const double ang = std::acos(std::clamp(dot(ci, cj), -1.0, 1.0));
            if (ang > tec.blocks[i].restBoundRad + tec.blocks[j].restBoundRad - 0.12) continue;
            const Vec3 delta = cj - ci;
            if (length(delta) < 1e-9) continue;
            const Vec3 dirIJ = normalized(delta);
            const Vec3 vi = cross(tec.blocks[i].omega, ci);
            const Vec3 vj = cross(tec.blocks[j].omega, cj);
            const double closing = dot(vi - vj, dirIJ);
            if (closing <= 0.0) continue;
            const Vec3 rawPole = cross(ci, dirIJ);
            if (length(rawPole) < 1e-9) continue;
            const Vec3 dampPole = normalized(rawPole);
            const double damp = closing * 0.65;
            tec.blocks[i].omega = tec.blocks[i].omega - dampPole * (damp * 0.5);
            tec.blocks[j].omega = tec.blocks[j].omega + dampPole * (damp * 0.5);
        }
    }

    // 4. Advance exact SO(3) rigid rotation of every continental block on S² (zero numerical diffusion).
    for (CrustBlock& b : tec.blocks) {
        b.rot = orthonormalizeMat(composeMat(rodriguesMat(b.omega, dtYears), b.rot));
    }

    refreshOceanicArcs(planet);
}

} // namespace derivean::sim
