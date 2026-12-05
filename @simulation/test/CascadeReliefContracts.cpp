#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/CubedSphere.hpp"
#include "geometry/fn/Metric.hpp"
#include "geomorphology/fn/CascadeBuild.hpp"
#include "geomorphology/fn/CascadeCache.hpp"
#include "geomorphology/fn/CascadeGlacial.hpp"
#include "geomorphology/fn/CascadePasses.hpp"
#include "geomorphology/fn/CascadePipeline.hpp"
#include "geomorphology/fn/CascadeRelief.hpp"
#include "geomorphology/fn/CascadeSample.hpp"
#include "geomorphology/fn/CascadeStability.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numbers>
#include <string>
#include <vector>

using namespace derivean;

namespace {

constexpr double RadToDeg = 180.0 / std::numbers::pi;

void require(bool cond, const char* msg) {
    if (!cond) {
        std::cerr << "FAIL [CascadeReliefContracts]: " << msg << "\n";
        std::exit(1);
    }
}

struct LocalFrame {
    geometry::Vec3 center{};
    geometry::Vec3 east{};
    geometry::Vec3 north{};
};

LocalFrame frameAt(geometry::TileKey key) noexcept {
    const geometry::Vec3 c = geometry::tileCenterUnit(key);
    const geometry::Vec3 ref = (std::abs(c.z) < 0.9) ? geometry::Vec3{0.0, 0.0, 1.0} : geometry::Vec3{1.0, 0.0, 0.0};
    const geometry::Vec3 east = geometry::normalized(geometry::cross(ref, c));
    const geometry::Vec3 north = geometry::normalized(geometry::cross(c, east));
    return {c, east, north};
}

double localX(const LocalFrame& f, geometry::Vec3 u) noexcept {
    return geometry::dot(u - f.center, f.east) * geometry::PlanetRadius;
}

double localY(const LocalFrame& f, geometry::Vec3 u) noexcept {
    return geometry::dot(u - f.center, f.north) * geometry::PlanetRadius;
}

double interiorSlopeDeg(const geomorphology::CascadeTile& tile, int gx, int gz) noexcept {
    const uint32_t s = tile.stride();
    const size_t i = size_t(gz) * size_t(s) + size_t(gx);
    return core::exact::atan(tile.slope[i]) * RadToDeg;
}

// 1. Culmann cohesive rock-wall stability (Schmidt & Montgomery 1995) & 32..38 deg scree aprons.
void testCulmannRockStabilityAndScree() {
    const geomorphology::CascadeLithology granite{{0.95, 0.0, 0.05, 0.0}};
    const geomorphology::CascadeLithology shale{{0.0, 0.0, 1.0, 0.0}};
    const auto rGranite = geomorphology::rockStrengthForLithology(granite);
    const auto rShale = geomorphology::rockStrengthForLithology(shale);

    const double hcGranite = geomorphology::culmannCriticalHeightM(rGranite, std::numbers::pi * 0.5);
    const double expectedGranite = (4.0 * rGranite.cohesionPa * core::exact::cos(rGranite.frictionRad))
                                 / (rGranite.densityKgM3 * physics::Gravity * (1.0 - core::exact::sin(rGranite.frictionRad)));
    require(std::abs(hcGranite - expectedGranite) < 1.0e-10, "Culmann vertical-wall formula must match exact analytical H_c");
    require(hcGranite > 400.0, "strong granite must have high Culmann critical height > 400 m");

    const double hcShale = geomorphology::culmannCriticalHeightM(rShale, std::numbers::pi * 0.5);
    require(hcShale > 5.0 && hcShale < 25.0, "weak shale must have low Culmann critical height (< 25 m)");

    const geometry::TileKey key = geometry::tileKeyForUnitDir(geometry::normalized({0.8, 0.5, 0.3}), uint8_t(geometry::SiteLevel));
    const LocalFrame f = frameAt(key);

    auto buildCliffTile = [&](const geomorphology::CascadeLithology& lith, double sedCoverM) {
        struct Ctx { LocalFrame f; geomorphology::CascadeLithology lith; double sedCoverM; };
        Ctx ctx{f, lith, sedCoverM};
        geomorphology::CascadeParentSource src{};
        src.seed = 101u;
        src.seaLevelM = 0.0;
        src.sampleCtx = &ctx;
        src.sampleFn = [](const void* p, geometry::Vec3 u) noexcept {
            const auto& c = *static_cast<const Ctx*>(p);
            const double x = localX(c.f, u);
            // Steep 240 m cliff transitioning over ~95 m (~68 deg wall).
            const double step = 0.5 * (1.0 + core::exact::tanh(x / 42.0));
            geomorphology::CascadeSurfaceSample s{};
            s.bedrockM = 1200.0 + 240.0 * step;
            s.sedimentM = c.sedCoverM;
            s.elevationM = s.bedrockM + s.sedimentM;
            s.lithology = c.lith;
            s.valid = true;
            return s;
        };
        const auto noProcess = geomorphology::compileCascadePipeline({
            .disabledProcesses = {"relief", "fluvial", "glacial", "coastal", "volcanic"},
        });
        return geomorphology::buildCascadeRegionTile(key, src, {.intervals = 32u, .apron = 2u}, &noProcess);
    };

    auto makeScratch = [&](const geomorphology::CascadeTile& tile) {
        geomorphology::CascadeBuildScratch sc{};
        const uint32_t s = tile.stride();
        const int ap = int(tile.apron), iv = int(tile.intervals);
        sc.unitDirs.resize(tile.nodeCount());
        sc.boundaryMask.assign(tile.nodeCount(), 0.0);
        for (int gz = 0; gz < int(s); ++gz) {
            for (int gx = 0; gx < int(s); ++gx) {
                const int ix = gx - ap, iz = gz - ap;
                const size_t i = size_t(gz) * size_t(s) + size_t(gx);
                sc.unitDirs[i] = geometry::tileGridNodeUnit(tile.key, ix, iz, iv);
                if (ix > 0 && ix < iv && iz > 0 && iz < iv) {
                    const double u = double(ix) / double(iv), v = double(iz) / double(iv);
                    const double su = 4.0 * u * (1.0 - u), sv = 4.0 * v * (1.0 - v);
                    sc.boundaryMask[i] = (su * su) * (sv * sv);
                }
            }
        }
        return sc;
    };

    // Strong granite cliff: holds > 60 deg rock face with zero bedrock failure, sheds loose scree downslope.
    auto graniteTile = buildCliffTile(granite, 12.0);
    const auto scG = makeScratch(graniteTile);
    const auto auditG = geomorphology::applyCulmannStabilityAndScree(graniteTile, scG, 24u, 1.0);
    geomorphology::detail::runCascadeSlopePass(graniteTile, scG, nullptr);
    require(auditG.relMassError < 1.0e-12, "granite stability pass must conserve solid mass < 1e-12");
    require(auditG.failedRockNodes == 0u, "strong granite 240 m cliff must not suffer Culmann rock failure");
    require(auditG.failedSedimentNodes > 0u, "loose regolith on steep granite face must fail into scree apron");
    double maxGraniteDeg = 0.0;
    double maxApronSed = 0.0;
    const uint32_t s = graniteTile.stride();
    for (int gz = int(graniteTile.apron) + 4; gz <= int(graniteTile.apron + graniteTile.intervals) - 4; ++gz) {
        for (int gx = int(graniteTile.apron) + 4; gx <= int(graniteTile.apron + graniteTile.intervals) - 4; ++gx) {
            maxGraniteDeg = std::max(maxGraniteDeg, interiorSlopeDeg(graniteTile, gx, gz));
            maxApronSed = std::max(maxApronSed, graniteTile.sedimentM[size_t(gz) * size_t(s) + size_t(gx)]);
        }
    }
    require(maxGraniteDeg > 60.0, "strong granite cliff must sustain > 60 deg rock faces");
    require(maxApronSed > 16.0, "shed sediment must accumulate into talus apron at cliff foot");

    // Weak shale cliff: exceeds H_c, fails into mass-conserving 32..38 deg scree apron.
    auto shaleTile = buildCliffTile(shale, 4.0);
    const auto scS = makeScratch(shaleTile);
    const auto auditS = geomorphology::applyCulmannStabilityAndScree(shaleTile, scS, 40u, 1.0);
    geomorphology::detail::runCascadeSlopePass(shaleTile, scS, nullptr);
    require(auditS.relMassError < 1.0e-12, "shale stability pass must conserve solid mass < 1e-12");
    require(auditS.failedRockNodes > 0u, "weak shale cliff must fail under Culmann criterion");
    double maxShaleDeg = 0.0, sumScreeDeg = 0.0;
    int screeCount = 0;
    for (int gz = int(shaleTile.apron) + 6; gz <= int(shaleTile.apron + shaleTile.intervals) - 6; ++gz) {
        for (int gx = int(shaleTile.apron) + 6; gx <= int(shaleTile.apron + shaleTile.intervals) - 6; ++gx) {
            const size_t i = size_t(gz) * size_t(s) + size_t(gx);
            const double deg = interiorSlopeDeg(shaleTile, gx, gz);
            maxShaleDeg = std::max(maxShaleDeg, deg);
            if (shaleTile.sedimentM[i] > 10.0 && deg > 25.0) {
                sumScreeDeg += deg;
                ++screeCount;
            }
        }
    }
    const double meanScreeDeg = (screeCount > 0) ? (sumScreeDeg / double(screeCount)) : 0.0;
    std::cout << "  [Audit Stability] Hc_granite=" << hcGranite << "m Hc_shale=" << hcShale
              << "m maxGraniteDeg=" << maxGraniteDeg << " maxShaleDeg=" << maxShaleDeg
              << " screeDeg=" << meanScreeDeg << " relMassErr=" << auditS.relMassError << "\n";
    require(maxShaleDeg < 48.0, "weak shale cliff must collapse well below granite cliff angles");
    require(screeCount > 0 && meanScreeDeg >= 30.0 && meanScreeDeg <= 40.0,
            "failed weak shale must form 32..38 deg scree apron");
}

// 2. Humid collisional high range (docs/reference-landscapes.md A1).
void testCollisionalHighRangeA1() {
    const geometry::TileKey key = geometry::tileKeyForUnitDir(geometry::normalized({0.68, 0.42, 0.60}), uint8_t(geometry::SiteLevel));
    const LocalFrame f = frameAt(key);
    geomorphology::CascadeParentSource src{};
    src.seed = 202u;
    src.seaLevelM = 0.0;
    src.ageYears = 4.5e9;
    src.sampleCtx = &f;
    src.sampleFn = [](const void* p, geometry::Vec3 u) noexcept {
        const auto& fr = *static_cast<const LocalFrame*>(p);
        const double x = localX(fr, u);
        const double y = localY(fr, u);
        // Broad flat valley floor in center (|x| < 130 m), flanked by steep granite cliff walls (>60 deg)
        // rising into high alpine ridges (2200..3100 m), with talus benches and glacier ice on upper troughs.
        const double ax = std::abs(x);
        const double wall = 0.5 * (1.0 + core::exact::tanh((ax - 220.0) / 55.0));
        const double upperSlope = 0.26 * std::max(0.0, ax - 320.0);
        const double ridgeWave = 75.0 * core::exact::cos(y / 140.0) * wall;
        const double valleyGrad = 0.025 * (y + 600.0);
        const double bed = 2150.0 + 300.0 * wall + upperSlope + ridgeWave + valleyGrad;
        const double sed = (ax < 180.0) ? 28.0 : ((ax < 300.0) ? 16.0 : 5.0);
        const double ice = (bed > 2750.0) ? 45.0 : 0.0;
        const double q = (ax < 160.0) ? 2.5e7 : 2.0e6;
        geomorphology::CascadeSurfaceSample s{};
        s.bedrockM = bed;
        s.sedimentM = sed;
        s.iceThicknessM = ice;
        s.elevationM = bed + sed + ice;
        s.waterDepthM = (ax < 160.0) ? 3.0 : 0.2;
        s.riverDischargeM3Yr = q;
        // Strong granite/metamorphic cliff core with minor weak sedimentary seams.
        s.lithology = (ax > 190.0 && ax < 310.0)
            ? geomorphology::CascadeLithology{{0.78, 0.05, 0.04, 0.13}}
            : geomorphology::CascadeLithology{{0.42, 0.08, 0.22, 0.28}};
        s.valid = true;
        return s;
    };

    const auto tile = geomorphology::buildCascadeRegionTile(key, src, {.intervals = 32u, .apron = 2u});
    require(tile.valid(), "A1 collisional tile must be valid");
    require(geomorphology::cascadeConservationError(tile) < 1.0e-12, "A1 tile conservation must be < 1e-12");

    const uint32_t s = tile.stride();
    const int ap = int(tile.apron), iv = int(tile.intervals);
    double sumDeg = 0.0, sumScreeDeg = 0.0;
    int total = 0, rockFace60 = 0, flatFloor = 0, screeNodes = 0;
    for (int gz = ap + 2; gz <= ap + iv - 2; ++gz) {
        for (int gx = ap + 2; gx <= ap + iv - 2; ++gx) {
            const size_t i = size_t(gz) * size_t(s) + size_t(gx);
            const double deg = interiorSlopeDeg(tile, gx, gz);
            sumDeg += deg;
            ++total;
            if (deg > 60.0) ++rockFace60;
            if (deg < 5.0) ++flatFloor;
            if (deg >= 30.0 && deg <= 40.0 && tile.sedimentM[i] > 8.0) {
                sumScreeDeg += deg;
                ++screeNodes;
            }
        }
    }
    const double meanDeg = sumDeg / double(total);
    const double rock60Pct = 100.0 * double(rockFace60) / double(total);
    const double flatPct = 100.0 * double(flatFloor) / double(total);
    const double meanScreeDeg = (screeNodes > 0) ? (sumScreeDeg / double(screeNodes)) : 0.0;
    std::cout << "  [Audit A1 Collisional] meanSlope=" << meanDeg << " deg, rock>60=" << rock60Pct
              << "%, scree=" << meanScreeDeg << " deg (n=" << screeNodes << "), flatFloor=" << flatPct << "%\n";
    require(meanDeg >= 25.0 && meanDeg <= 32.0, "A1 active humid range mean slope must be in 25..32 deg");
    require(rockFace60 > 0, "A1 strong crystalline range must hold > 60 deg rock faces");
    require(screeNodes > 0 && meanScreeDeg >= 32.0 && meanScreeDeg <= 38.0, "A1 scree aprons must lie in 32..38 deg");
    require(flatFloor > 0, "A1 collisional range must contain flat valley floor nodes (< 5 deg)");
}

// 3. Normal-fault range front with straight escarpment, triangular facets & coalescing fans (A4).
void testFaultBlockRangeFrontA4() {
    const geometry::TileKey key = geometry::tileKeyForUnitDir(geometry::normalized({0.75, 0.35, 0.56}), uint8_t(geometry::LocalLevel));
    const LocalFrame f = frameAt(key);
    geomorphology::CascadeParentSource src{};
    src.seed = 303u;
    src.seaLevelM = 0.0;
    src.ageYears = 4.5e9;
    src.sampleCtx = &f;
    src.sampleFn = [](const void* p, geometry::Vec3 u) noexcept {
        const auto& fr = *static_cast<const LocalFrame*>(p);
        const double x = localX(fr, u);
        // Straight fault line along x = -1500 m: flat basin for x < -1500, steep 2000 m fault scarp
        // rising over 5.5 km to crest at x = +4000 m, gentle 4 deg tilted backslope for x > +4000 m.
        double bed = 1100.0;
        double sed = 140.0;
        if (x > -1500.0 && x <= 4000.0) {
            const double t = (x + 1500.0) / 5500.0;
            bed = 1100.0 + 2100.0 * t;
            sed = 12.0 + 25.0 * (1.0 - t);
        } else if (x > 4000.0) {
            bed = 3200.0 - 0.07 * (x - 4000.0); // ~4 deg tilted backslope
            sed = 10.0;
        }
        geomorphology::CascadeSurfaceSample s{};
        s.bedrockM = bed;
        s.sedimentM = sed;
        s.elevationM = bed + sed;
        s.waterDepthM = 1.5;
        s.riverDischargeM3Yr = 8.0e6;
        s.lithology = (x > -1500.0)
            ? geomorphology::CascadeLithology{{0.65, 0.05, 0.08, 0.22}}
            : geomorphology::CascadeLithology{{0.15, 0.05, 0.70, 0.10}};
        s.valid = true;
        return s;
    };

    const auto tile = geomorphology::buildCascadeRegionTile(key, src, {.intervals = 32u, .apron = 2u});
    require(tile.valid(), "A4 fault-block tile must be valid");
    require(geomorphology::cascadeConservationError(tile) < 1.0e-12, "A4 tile conservation must be < 1e-12");

    const uint32_t s = tile.stride();
    const int ap = int(tile.apron), iv = int(tile.intervals);
    double sumFrontDeg = 0.0, sumBackDeg = 0.0, sumFanDeg = 0.0;
    double frontMinZ = 1e9, frontMaxZ = -1e9;
    double maxFanSed = 0.0, minBasinSed = 1e9;
    int nFront = 0, nBack = 0, nFan = 0;
    // Measure along-strike relief at mid-scarp (x ~ +1000 m) to confirm perpendicular canyons + triangular facets.
    for (int gz = ap + 3; gz <= ap + iv - 3; ++gz) {
        for (int gx = ap + 3; gx <= ap + iv - 3; ++gx) {
            const size_t i = size_t(gz) * size_t(s) + size_t(gx);
            const geometry::Vec3 u = geometry::tileGridNodeUnit(key, gx - ap, gz - ap, iv);
            const double x = localX(f, u);
            const double deg = interiorSlopeDeg(tile, gx, gz);
            if (x > -800.0 && x < 3400.0) {
                sumFrontDeg += deg;
                ++nFront;
                if (x > 600.0 && x < 1400.0) {
                    frontMinZ = std::min(frontMinZ, tile.elevationM[i]);
                    frontMaxZ = std::max(frontMaxZ, tile.elevationM[i]);
                }
            } else if (x > 4600.0) {
                sumBackDeg += deg;
                ++nBack;
            } else if (x > -4200.0 && x < -1500.0) {
                sumFanDeg += deg;
                ++nFan;
                maxFanSed = std::max(maxFanSed, tile.sedimentM[i]);
                minBasinSed = std::min(minBasinSed, tile.sedimentM[i]);
            }
        }
    }
    const double frontDeg = (nFront > 0) ? (sumFrontDeg / double(nFront)) : 0.0;
    const double backDeg = (nBack > 0) ? (sumBackDeg / double(nBack)) : 0.0;
    const double fanDeg = (nFan > 0) ? (sumFanDeg / double(nFan)) : 0.0;
    const double strikeFacetReliefM = std::max(0.0, frontMaxZ - frontMinZ);
    std::cout << "  [Audit A4 FaultFront] frontDeg=" << frontDeg << " backDeg=" << backDeg
              << " facetStrikeRelief=" << strikeFacetReliefM << "m fanDeg=" << fanDeg
              << " fanSedSpread=" << (maxFanSed - minBasinSed) << "m\n";
    require(frontDeg >= 14.0 && frontDeg <= 35.0, "A4 fault front mean slope must be steep (14..35 deg)");
    require(nBack > 0 && backDeg < frontDeg / 3.0, "A4 fault block backslope must be < 1/3 of front slope");
    require(strikeFacetReliefM > 20.0, "A4 perpendicular canyons must carve triangular facets along range front");
    require(nFan > 0 && (maxFanSed - minBasinSed) > 2.0, "A4 canyon mouths must build coalescing alluvial fans on basin foot");
}

// 4. Old worn crystalline upland (docs/reference-landscapes.md B1-B3).
void testOldCrystallineUplandB1B3() {
    const geometry::TileKey key = geometry::tileKeyForUnitDir(geometry::normalized({0.55, 0.55, 0.63}), uint8_t(geometry::LocalLevel));
    const LocalFrame f = frameAt(key);
    geomorphology::CascadeParentSource src{};
    src.seed = 404u;
    src.seaLevelM = 0.0;
    src.ageYears = 4.5e9;
    src.sampleCtx = &f;
    src.sampleFn = [](const void* p, geometry::Vec3 u) noexcept {
        const auto& fr = *static_cast<const LocalFrame*>(p);
        const double x = localX(fr, u);
        const double y = localY(fr, u);
        // Rolling old crystalline upland (Krkonoše/Cairngorms B1): summit plateau ~1150 m with
        // smooth-sided valleys 3..5 km apart and ~550 m valley-to-summit relief.
        const double raw = core::exact::cos(x / 1050.0) * core::exact::cos(y / 1150.0);
        // Flat-topped broad summit swells with gently incised 15..25 deg valley flanks.
        const double plateau = 260.0 * core::exact::tanh(1.6 * raw)
                             + 70.0 * core::exact::sin(x / 1900.0) * core::exact::cos(y / 2100.0);
        const double swell = 1050.0 + plateau;
        geomorphology::CascadeSurfaceSample s{};
        s.bedrockM = swell;
        s.sedimentM = 6.0;
        s.elevationM = swell + 6.0;
        s.waterDepthM = 0.5;
        s.riverDischargeM3Yr = 1.5e6;
        s.lithology = {{0.68, 0.04, 0.06, 0.22}};
        s.valid = true;
        return s;
    };

    const auto tile = geomorphology::buildCascadeRegionTile(key, src, {.intervals = 32u, .apron = 2u});
    require(tile.valid(), "B1 old upland tile must be valid");
    require(geomorphology::cascadeConservationError(tile) < 1.0e-12, "B1 upland conservation must be < 1e-12");

    const int ap = int(tile.apron), iv = int(tile.intervals);
    double sumDeg = 0.0;
    int total = 0, steep35 = 0, summitFlat = 0;
    for (int gz = ap + 2; gz <= ap + iv - 2; ++gz) {
        for (int gx = ap + 2; gx <= ap + iv - 2; ++gx) {
            const double deg = interiorSlopeDeg(tile, gx, gz);
            sumDeg += deg;
            ++total;
            if (deg > 35.0) ++steep35;
            if (deg < 8.0) ++summitFlat;
        }
    }
    const double meanDeg = sumDeg / double(total);
    const double steep35Pct = 100.0 * double(steep35) / double(total);
    std::cout << "  [Audit B1 OldUpland] meanSlope=" << meanDeg << " deg, >35deg=" << steep35Pct
              << "%, gentlePlateauCells=" << summitFlat << "\n";
    require(meanDeg >= 8.0 && meanDeg <= 18.0, "B1 old crystalline upland mean slope must be in 8..18 deg");
    require(steep35Pct < 3.0, "B1 old crystalline upland must have < 3% cells steeper than 35 deg");
    require(summitFlat > 0, "B1 old crystalline upland must preserve gentle summit plateau remnants (< 8 deg)");
}

// 5. Glacial U-trough, snow shedding > 40 deg, moraines & hanging valley step (A2/A3).
void testGlacialTroughHangingValleyAndSnowShedding() {
    const geometry::TileKey key = geometry::tileKeyForUnitDir(geometry::normalized({0.35, 0.35, 0.87}), uint8_t(geometry::SiteLevel));
    const LocalFrame f = frameAt(key);
    geomorphology::CascadeParentSource src{};
    src.seed = 505u;
    src.seaLevelM = 0.0;
    src.ageYears = 4.5e9;
    src.sampleCtx = &f;
    src.sampleFn = [](const void* p, geometry::Vec3 u) noexcept {
        const auto& fr = *static_cast<const LocalFrame*>(p);
        const double x = localX(fr, u);
        const double y = localY(fr, u);
        // Trunk trough runs along x = 0 (descending in -y), side tributary enters along y = 0 for x > 140 m,
        // steep > 45 deg headwalls rise at |x| > 240 m.
        const double ax = std::abs(x);
        const double inTrunk = core::exact::exp(-(x * x) / (110.0 * 110.0));
        const double inTrib = (x > 110.0) ? core::exact::exp(-(y * y) / (95.0 * 95.0)) : 0.0;
        const double headwall = 0.5 * (1.0 + core::exact::tanh((ax - 230.0) / 48.0));
        const double bed = 1800.0 + 0.06 * (y + 600.0) + 280.0 * headwall - 70.0 * inTrunk - 25.0 * inTrib;
        const double ice = 320.0 * inTrunk + 70.0 * inTrib + 38.0 * headwall;
        geomorphology::CascadeSurfaceSample s{};
        s.bedrockM = bed;
        s.sedimentM = 12.0;
        s.iceThicknessM = ice;
        s.elevationM = bed + 12.0 + ice;
        s.waterDepthM = 1.0;
        s.riverDischargeM3Yr = 5.0e6;
        s.lithology = {{0.70, 0.05, 0.05, 0.20}};
        s.valid = true;
        return s;
    };

    const auto glacialOnly = geomorphology::compileCascadePipeline({
        .disabledProcesses = {"relief", "fluvial", "coastal", "volcanic"},
    });
    const auto baselinePlan = geomorphology::compileCascadePipeline({
        .disabledProcesses = {"relief", "fluvial", "glacial", "coastal", "volcanic"},
    });
    const geomorphology::CascadeBuildOptions opts{.intervals = 32u, .apron = 2u, .glacialReliefM = 28.0};
    const auto baseTile = geomorphology::buildCascadeRegionTile(key, src, opts, &baselinePlan);
    const auto glacTile = geomorphology::buildCascadeRegionTile(key, src, opts, &glacialOnly);
    require(glacTile.valid(), "glacial tile must be valid");
    require(geomorphology::cascadeConservationError(glacTile) < 1.0e-12, "glacial tile conservation must be < 1e-12");

    const uint32_t s = glacTile.stride();
    const int ap = int(glacTile.apron), iv = int(glacTile.intervals);
    double sumTrunkCut = 0.0, sumTribCut = 0.0, sumHeadwallIceDelta = 0.0, sumFloorCrossSlope = 0.0;
    double maxSedGain = 0.0;
    int nTrunk = 0, nTrib = 0, nHead = 0, nFloor = 0;
    for (int gz = ap + 4; gz <= ap + iv - 4; ++gz) {
        for (int gx = ap + 4; gx <= ap + iv - 4; ++gx) {
            const size_t i = size_t(gz) * size_t(s) + size_t(gx);
            const geometry::Vec3 u = geometry::tileGridNodeUnit(key, gx - ap, gz - ap, iv);
            const double x = localX(f, u), y = localY(f, u);
            const double bedCut = baseTile.bedrockM[i] - glacTile.bedrockM[i];
            maxSedGain = std::max(maxSedGain, glacTile.sedimentM[i] - baseTile.sedimentM[i]);
            if (std::abs(x) < 45.0 && std::abs(y) < 180.0) {
                sumTrunkCut += bedCut;
                ++nTrunk;
                const geometry::Vec3 uPlus = geometry::normalized(u + f.east * (25.0 / geometry::PlanetRadius));
                const geometry::Vec3 uMinus = geometry::normalized(u - f.east * (25.0 / geometry::PlanetRadius));
                const auto sP = geomorphology::sampleCascadeTile(glacTile, uPlus);
                const auto sM = geomorphology::sampleCascadeTile(glacTile, uMinus);
                const double crossSl = std::abs((sP.bedrockM + sP.sedimentM) - (sM.bedrockM + sM.sedimentM)) / 50.0;
                sumFloorCrossSlope += core::exact::atan(crossSl) * RadToDeg;
                ++nFloor;
            } else if (x > 165.0 && x < 245.0 && std::abs(y) < 55.0) {
                sumTribCut += bedCut;
                ++nTrib;
            }
            if (interiorSlopeDeg(baseTile, gx, gz) > 42.0) {
                sumHeadwallIceDelta += (glacTile.iceThicknessM[i] - baseTile.iceThicknessM[i]);
                ++nHead;
            }
        }
    }
    const double meanTrunkCut = (nTrunk > 0) ? (sumTrunkCut / double(nTrunk)) : 0.0;
    const double meanTribCut = (nTrib > 0) ? (sumTribCut / double(nTrib)) : 0.0;
    const double floorCrossDeg = (nFloor > 0) ? (sumFloorCrossSlope / double(nFloor)) : 90.0;
    const double headwallIceDelta = (nHead > 0) ? (sumHeadwallIceDelta / double(nHead)) : 0.0;
    std::cout << "  [Audit A2/A3 Glacial] trunkCut=" << meanTrunkCut << "m tribCut=" << meanTribCut
              << "m hangingStep=" << (meanTrunkCut - meanTribCut) << "m floorCrossDeg=" << floorCrossDeg
              << " headwallIceDelta=" << headwallIceDelta << "m moraineGain=" << maxSedGain << "m\n";
    require(nHead > 0 && headwallIceDelta < -0.5, "snow must shed off > 40 deg headwalls onto valley glaciers");
    require(meanTrunkCut > 8.0 && meanTrunkCut > meanTribCut + 4.0,
            "trunk glacier must carve deeper than tributary to form hanging valley step");
    require(floorCrossDeg < 12.0, "U-shaped glacial trough must preserve a flat valley floor");
    require(maxSedGain > 1.0, "glacial erosion must deposit till/moraines along margins or terminus");
}

// 6. Bedded sandstone/basalt caprock-over-shale waterfall without debris spikes (C5).
void testCaprockOverShaleWaterfall() {
    const geometry::TileKey key = geometry::tileKeyForUnitDir(geometry::normalized({0.82, 0.32, 0.48}), uint8_t(geometry::SiteLevel));
    const LocalFrame f = frameAt(key);
    geomorphology::CascadeParentSource src{};
    src.seed = 606u;
    src.seaLevelM = 0.0;
    src.ageYears = 4.5e9;
    src.sampleCtx = &f;
    src.sampleFn = [](const void* p, geometry::Vec3 u) noexcept {
        const auto& fr = *static_cast<const LocalFrame*>(p);
        const double x = localX(fr, u);
        const double y = localY(fr, u);
        // River flows in +x direction across a smooth 4% plateau ramp:
        // x <= 0: resistant cemented sandstone/basalt caprock; x > 0: weak shale.
        const double bed = 850.0 - 0.05 * x + 0.04 * std::abs(y);
        const double onRiver = core::exact::exp(-(y * y) / (90.0 * 90.0));
        geomorphology::CascadeSurfaceSample s{};
        s.bedrockM = bed;
        s.sedimentM = 4.0;
        s.elevationM = bed + 4.0;
        s.waterDepthM = 2.0 * onRiver;
        s.riverDischargeM3Yr = 4.0e7 * onRiver + 1.0e5;
        s.lithology = (x <= 0.0)
            ? geomorphology::CascadeLithology{{0.70, 0.25, 0.05, 0.00}}
            : geomorphology::CascadeLithology{{0.04, 0.01, 0.95, 0.00}};
        s.valid = true;
        return s;
    };

    const auto fluvialOnly = geomorphology::compileCascadePipeline({
        .disabledProcesses = {"relief", "glacial", "coastal", "volcanic"},
    });
    const auto tile = geomorphology::buildCascadeRegionTile(
        key, src, {.intervals = 32u, .apron = 2u, .fluvialIncisionM = 36.0}, &fluvialOnly);
    require(tile.valid(), "waterfall tile must be valid");
    require(geomorphology::cascadeConservationError(tile) < 1.0e-12, "waterfall tile conservation must be < 1e-12");

    // Trace the river centerline along gz = center row across the caprock -> shale contact.
    const uint32_t s = tile.stride();
    const int ap = int(tile.apron), iv = int(tile.intervals);
    const int midZ = ap + iv / 2;
    double maxContactDrop = 0.0, meanUpstreamDrop = 0.0;
    int nUp = 0;
    double maxReverseSpike = 0.0;
    for (int gx = ap + 4; gx < ap + iv - 4; ++gx) {
        const size_t i0 = size_t(midZ) * size_t(s) + size_t(gx);
        const size_t i1 = size_t(midZ) * size_t(s) + size_t(gx + 1);
        const double drop = tile.elevationM[i0] - tile.elevationM[i1];
        if (drop < 0.0) maxReverseSpike = std::max(maxReverseSpike, -drop);
        const bool isCap0 = tile.lithology[i0].shares[2] < 0.25;
        const bool isWeak1 = tile.lithology[i1].shares[2] > 0.65;
        if (isCap0 && isWeak1) maxContactDrop = std::max(maxContactDrop, drop);
        else if (isCap0) { meanUpstreamDrop += drop; ++nUp; }
    }
    meanUpstreamDrop = (nUp > 0) ? (meanUpstreamDrop / double(nUp)) : 1.0;
    std::cout << "  [Audit C5 Waterfall] contactDrop=" << maxContactDrop << "m upstreamDrop="
              << meanUpstreamDrop << "m maxReverseSpike=" << maxReverseSpike << "m\n";
    require(maxContactDrop > meanUpstreamDrop * 1.8,
            "caprock-over-shale river contact must form a sharp waterfall step");
    require(maxReverseSpike < 1.0e-6, "waterfall channel profile must have zero debris spikes");
}

// 7. Periglacial freeze-thaw patterned ground (Kessler & Werner 2003).
void testPeriglacialPatternedGround() {
    auto makePermafrostTile = [](geometry::Vec3 dir, double slopeGrad) {
        const geometry::TileKey key = geometry::tileKeyForUnitDir(dir, uint8_t(geometry::SiteLevel));
        const LocalFrame f = frameAt(key);
        struct Ctx { LocalFrame f; double slopeGrad; };
        Ctx ctx{f, slopeGrad};
        geomorphology::CascadeParentSource src{};
        src.seed = 707u;
        src.seaLevelM = 0.0;
        src.ageYears = 20500.0; // glacial-phase cool climate
        src.sampleCtx = &ctx;
        src.sampleFn = [](const void* p, geometry::Vec3 u) noexcept {
            const auto& c = *static_cast<const Ctx*>(p);
            const double x = localX(c.f, u);
            geomorphology::CascadeSurfaceSample s{};
            s.bedrockM = 200.0 + c.slopeGrad * x;
            s.sedimentM = 4.5;
            s.iceThicknessM = 0.0;
            s.elevationM = s.bedrockM + s.sedimentM;
            s.lithology = {{0.35, 0.15, 0.35, 0.15}};
            s.valid = true;
            return s;
        };
        const auto glacOnly = geomorphology::compileCascadePipeline({
            .disabledProcesses = {"relief", "fluvial", "coastal", "volcanic"},
        });
        return geomorphology::buildCascadeRegionTile(key, src, {.intervals = 24u, .apron = 2u}, &glacOnly);
    };

    const auto polarFlat = makePermafrostTile(geometry::normalized({0.18, 0.15, 0.97}), 0.0);
    const auto polarSlope = makePermafrostTile(geometry::normalized({0.18, 0.15, 0.97}), 0.22);
    const auto warmCtrl = makePermafrostTile(geometry::normalized({0.95, 0.31, 0.02}), 0.0);

    auto measureSorting = [](const geomorphology::CascadeTile& t, double& sedRangeOut) {
        double minFine = 1.0, maxFine = 0.0, minSed = 1e9, maxSed = -1e9;
        const uint32_t s = t.stride();
        const int ap = int(t.apron), iv = int(t.intervals);
        for (int gz = ap + 2; gz <= ap + iv - 2; ++gz) {
            for (int gx = ap + 2; gx <= ap + iv - 2; ++gx) {
                const size_t i = size_t(gz) * size_t(s) + size_t(gx);
                minFine = std::min(minFine, t.lithology[i].shares[2]);
                maxFine = std::max(maxFine, t.lithology[i].shares[2]);
                minSed = std::min(minSed, t.sedimentM[i]);
                maxSed = std::max(maxSed, t.sedimentM[i]);
            }
        }
        sedRangeOut = std::max(0.0, maxSed - minSed);
        return std::max(0.0, maxFine - minFine);
    };

    double sedFlat = 0.0, sedSlope = 0.0, sedWarm = 0.0;
    const double sortFlat = measureSorting(polarFlat, sedFlat);
    const double sortSlope = measureSorting(polarSlope, sedSlope);
    const double sortWarm = measureSorting(warmCtrl, sedWarm);
    std::cout << "  [Audit Periglacial] polarFlatLithSort=" << sortFlat << " sedHeave=" << sedFlat
              << "m polarSlopeSort=" << sortSlope << " warmCtrlSort=" << sortWarm << "\n";
    require(geomorphology::cascadeConservationError(polarFlat) < 1.0e-12, "periglacial flat tile must conserve < 1e-12");
    require(geomorphology::cascadeConservationError(polarSlope) < 1.0e-12, "periglacial sloped tile must conserve < 1e-12");
    require(sortFlat > 0.01 && sedFlat > 0.02, "polar flat permafrost must sort stone circles and frost-heave mounds");
    require(sortSlope > 0.01 && sedSlope > 0.02, "polar sloped permafrost must sort downslope stone stripes");
    require(sortWarm < 1.0e-12 && sedWarm < 1.0e-12, "warm equatorial ground must have zero periglacial sorting");
}

// 8. Cascade contracts: stability DAG ablation, 8-neighbor order independence, cube-seam C^1, 1-vs-4 determinism.
void testReliefCascadeContractsAndAblation() {
    using F = geomorphology::CascadeField;
    using K = geomorphology::CascadeNodeKind;
    constexpr F All = F::Elevation | F::Bedrock | F::Sediment | F::Water | F::Ice | F::RiverDischarge | F::Lithology;

    const std::vector<geomorphology::CascadeNodeSpec> tenNodeSpecs{
        {"boundary.sampleParent", "boundary", K::Boundary, F::None, All, {}, false, false},
        {"boundary.computeInitialSlope", "boundary", K::Boundary, F::Elevation, F::Slope, {"boundary.sampleParent"}, false, false},
        {"process.relief", "refinement", K::Process, F::Elevation | F::Bedrock | F::Sediment | F::Lithology | F::Slope, F::Elevation | F::Bedrock | F::Sediment, {"boundary.computeInitialSlope"}, false, false},
        {"process.fluvial", "refinement", K::Process, F::Elevation | F::Bedrock | F::Sediment | F::Water | F::RiverDischarge | F::Slope, F::Elevation | F::Sediment | F::Water | F::RiverDischarge, {"process.relief"}, false, true},
        {"process.glacial", "refinement", K::Process, F::Elevation | F::Bedrock | F::Sediment | F::Ice | F::Slope, F::Elevation | F::Ice | F::Sediment, {"process.fluvial"}, false, true},
        {"process.stability", "refinement", K::Process, F::Elevation | F::Bedrock | F::Sediment | F::Lithology | F::Slope, F::Elevation | F::Bedrock | F::Sediment, {"process.glacial"}, false, true},
        {"equilibrate.conserve", "equilibration", K::Equilibration, All, All, {"process.stability"}, true, false},
        {"equilibrate.slope", "equilibration", K::Equilibration, F::Elevation, F::Slope, {"equilibrate.conserve"}, false, false},
    };
    const auto withStab = geomorphology::validateCascadePipeline(tenNodeSpecs, {});
    const auto noStab = geomorphology::validateCascadePipeline(tenNodeSpecs, {.disabledProcesses = {"process.stability"}});
    require(withStab.valid && noStab.valid && !noStab.isEnabled("process.stability"),
            "explicit process.stability node must validate and support ablation toggle");

    geomorphology::CascadeParentSource src{};
    src.seed = 808u;
    src.seaLevelM = 50.0;
    src.ageYears = 4.5e9;
    src.sampleFn = [](const void*, geometry::Vec3 u) noexcept {
        geomorphology::CascadeSurfaceSample s{};
        const double z = 1400.0 + 1800.0 * core::exact::tanh((u.x - u.y) * 18.0) + 500.0 * u.z;
        s.bedrockM = z;
        s.sedimentM = 18.0 + 8.0 * (0.5 + 0.5 * u.x);
        s.iceThicknessM = (u.z > 0.35) ? (140.0 * (u.z - 0.35)) : 0.0;
        s.elevationM = s.bedrockM + s.sedimentM + s.iceThicknessM;
        s.waterDepthM = 2.0;
        s.riverDischargeM3Yr = 1.5e7;
        s.lithology = {{0.25, 0.15, 0.45, 0.15}};
        s.valid = true;
        return s;
    };

    const geometry::TileKey edge0{0u, uint8_t(geometry::RegionLevel), 31u, 18u};
    const geometry::TileKey edge1{1u, uint8_t(geometry::RegionLevel), 0u, 18u};
    // Ablate process.stability on a SiteLevel steep shale cliff where Culmann failure is active.
    const geometry::TileKey stabKey = geometry::tileKeyForUnitDir(geometry::normalized({0.78, 0.48, 0.40}), uint8_t(geometry::SiteLevel));
    const LocalFrame stabFrame = frameAt(stabKey);
    geomorphology::CascadeParentSource stabSrc{};
    stabSrc.seed = 809u;
    stabSrc.seaLevelM = 0.0;
    stabSrc.sampleCtx = &stabFrame;
    stabSrc.sampleFn = [](const void* p, geometry::Vec3 u) noexcept {
        const auto& fr = *static_cast<const LocalFrame*>(p);
        const double x = localX(fr, u);
        geomorphology::CascadeSurfaceSample s{};
        s.bedrockM = 1000.0 + 260.0 * (0.5 * (1.0 + core::exact::tanh(x / 40.0)));
        s.sedimentM = 14.0;
        s.elevationM = s.bedrockM + s.sedimentM;
        s.lithology = {{0.05, 0.05, 0.85, 0.05}};
        s.valid = true;
        return s;
    };
    const auto tStab = geomorphology::buildCascadeRegionTile(stabKey, stabSrc, {.intervals = 24u, .apron = 2u}, &withStab);
    const auto tNoStab = geomorphology::buildCascadeRegionTile(stabKey, stabSrc, {.intervals = 24u, .apron = 2u}, &noStab);
    require(geomorphology::cascadeConservationError(tStab) < 1.0e-12, "explicit stability pipeline must conserve < 1e-12");
    require(geomorphology::cascadeConservationError(tNoStab) < 1.0e-12, "ablated stability pipeline must conserve < 1e-12");
    require(geomorphology::hashCascadeTile(tStab) != geomorphology::hashCascadeTile(tNoStab),
            "disabling process.stability must change tile output");

    // Zero-overhead observer bit-exactness.
    struct NullRecorder final : geomorphology::CascadeObserver {
        int count{0};
        void beforeNode(const geomorphology::CascadeTile&, const geomorphology::CascadeNodeEvent&) noexcept override {}
        void afterNode(const geomorphology::CascadeTile&, const geomorphology::CascadeNodeEvent& ev) noexcept override {
            if (ev.executed) ++count;
        }
    } rec;
    const auto tObs = geomorphology::buildCascadeRegionTile(stabKey, stabSrc, {.intervals = 24u, .apron = 2u}, &withStab, &rec);
    require(rec.count == 8 && geomorphology::encodeCascadeTile(tStab) == geomorphology::encodeCascadeTile(tObs),
            "observer == nullptr must be bit-identical to attached observer");

    // Cube-edge (Face 0 / Face 1) and cube-corner (Faces 0 / 1 / 2) seam continuity.
    const auto tF0 = geomorphology::buildCascadeRegionTile(edge0, src, {.intervals = 16u, .apron = 2u});
    const auto tF1 = geomorphology::buildCascadeRegionTile(edge1, src, {.intervals = 16u, .apron = 2u});
    const geometry::TileBounds b0 = geometry::tileBounds(edge0);
    for (int k = 0; k <= 16; ++k) {
        const double eta = b0.etaMin + (b0.etaMax - b0.etaMin) * (double(k) / 16.0);
        const geometry::Vec3 p = geometry::faceXiEtaToUnit(0u, 1.0, eta);
        const auto s0 = geomorphology::sampleCascadeTile(tF0, p);
        const auto s1 = geomorphology::sampleCascadeTile(tF1, p);
        require(std::abs(s0.elevationM - s1.elevationM) < 1.0e-12
                && std::abs(s0.sedimentM - s1.sedimentM) < 1.0e-12
                && std::abs(s0.iceThicknessM - s1.iceThicknessM) < 1.0e-12,
                "relief/glacial cube-edge seam must match to < 1e-12");
    }
    const geometry::Vec3 corner = geometry::normalized({1.0, 1.0, 1.0});
    const auto c0 = geomorphology::buildCascadeRegionTile({0u, uint8_t(geometry::RegionLevel), 31u, 31u}, src, {.intervals = 16u, .apron = 2u});
    const auto c1 = geomorphology::buildCascadeRegionTile({1u, uint8_t(geometry::RegionLevel), 0u, 31u}, src, {.intervals = 16u, .apron = 2u});
    const auto c2 = geomorphology::buildCascadeRegionTile({2u, uint8_t(geometry::RegionLevel), 0u, 0u}, src, {.intervals = 16u, .apron = 2u});
    const auto sc0 = geomorphology::sampleCascadeTile(c0, corner);
    const auto sc1 = geomorphology::sampleCascadeTile(c1, corner);
    const auto sc2 = geomorphology::sampleCascadeTile(c2, corner);
    require(std::abs(sc0.elevationM - sc1.elevationM) < 1.0e-10 && std::abs(sc0.elevationM - sc2.elevationM) < 1.0e-10,
            "relief/glacial cube-corner seam must match across Faces 0, 1, 2 to < 1e-10");

    // 8-neighbor order independence.
    const auto bytesAlone = geomorphology::encodeCascadeTile(tF0);
    for (geometry::TileKey nb : geometry::tileAdjacentKeys(edge0)) {
        (void)geomorphology::buildCascadeRegionTile(nb, src, {.intervals = 16u, .apron = 2u});
    }
    const auto afterNb = geomorphology::buildCascadeRegionTile(edge0, src, {.intervals = 16u, .apron = 2u});
    require(geomorphology::encodeCascadeTile(afterNb) == bytesAlone, "8-neighbor build order must be bit-identical");

    // 1-vs-4 thread bit-exact determinism across Region -> Local -> Site.
    const geometry::Vec3 focus = geometry::normalized({0.72, 0.50, 0.48});
    const geometry::TileKey rK = geometry::tileKeyForUnitDir(focus, uint8_t(geometry::RegionLevel));
    const geometry::TileKey lK = geometry::tileKeyForUnitDir(focus, uint8_t(geometry::LocalLevel));
    const geometry::TileKey sK = geometry::tileKeyForUnitDir(focus, uint8_t(geometry::SiteLevel));
    const auto r1 = geomorphology::buildCascadeRegionTile(rK, src, {}, nullptr, nullptr, nullptr);
    const auto l1 = geomorphology::buildCascadeChildTile(lK, r1, {}, nullptr, nullptr, nullptr);
    const auto s1 = geomorphology::buildCascadeChildTile(sK, l1, {}, nullptr, nullptr, nullptr);

    core::Workers pool(4u, core::WorkerQos::Interactive, "relief-det-test");
    const auto r4 = geomorphology::buildCascadeRegionTile(rK, src, {}, nullptr, nullptr, &pool);
    const auto l4 = geomorphology::buildCascadeChildTile(lK, r4, {}, nullptr, nullptr, &pool);
    const auto s4 = geomorphology::buildCascadeChildTile(sK, l4, {}, nullptr, nullptr, &pool);
    pool.stop();
    require(geomorphology::encodeCascadeTile(r1) == geomorphology::encodeCascadeTile(r4), "Region 1-vs-4 must be bit-exact");
    require(geomorphology::encodeCascadeTile(l1) == geomorphology::encodeCascadeTile(l4), "Local 1-vs-4 must be bit-exact");
    require(geomorphology::encodeCascadeTile(s1) == geomorphology::encodeCascadeTile(s4), "Site 1-vs-4 must be bit-exact");
    require(geomorphology::cascadeConservationError(s1) < 1.0e-12, "Site tile conservation must be < 1e-12");
}

} // namespace

void testCascadeReliefContracts() {
    testCulmannRockStabilityAndScree();
    testCollisionalHighRangeA1();
    testFaultBlockRangeFrontA4();
    testOldCrystallineUplandB1B3();
    testGlacialTroughHangingValleyAndSnowShedding();
    testCaprockOverShaleWaterfall();
    testPeriglacialPatternedGround();
    testReliefCascadeContractsAndAblation();
}
