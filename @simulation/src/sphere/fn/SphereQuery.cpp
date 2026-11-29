// Cohesive ECEF spherical world queries, terrain voxel sampling and their world lifecycle (~730 lines).
#include "sphere/fn/Tsunami.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "core/fn/Exact.hpp"

#include "astronomy/fn/Place.hpp"
#include "astronomy/fn/Sky.hpp"
#include "core/fn/Hash.hpp"
#include "core/fn/Noise.hpp"
#include "geometry/constant/Sphere.hpp"
#include "sphere/constant/Weather.hpp"
#include "sphere/fn/GeoEvents.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/Impacts.hpp"
#include "sphere/fn/ImpactTransport.hpp"
#include "sphere/fn/MagmaComposition.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/SpherePlanet.hpp"
#include "sphere/fn/SphereRelief.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "sphere/fn/VolcanicTerrain.hpp"
#include "sphere/fn/VolcanicAsh.hpp"
#include "sphere/fn/VolcanicDeposit.hpp"
#include "sphere/fn/VolcanicFlow.hpp"
#include "sphere/fn/VolcanicSource.hpp"
#include "water/fn/FreshwaterIce.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double GravityAccel = 9.81;

double posMod(double x, double period) {
    return x - period * std::floor(x / period);
}

void refreshGeoEvents(SphereWorld& world) {
    const double now = world.instant.seconds;
    world.activeEvents = activeGeoEvents(world.planet, world.geoSites, now);
    world.visibleEruptions.clear();
    appendEruptions(world.geoSites, now - VolcanicColumnTailSeconds, std::nextafter(now, now + 1.0), world.visibleEruptions);
    if (world.planet.volcanicDeposits) {
        for (auto& event : world.activeEvents)
            if (event.kind == GeoEventKind::Eruption) event.ventElevationM = volcanicMouthElevation(world.planet, event);
        for (auto& event : world.visibleEruptions) event.ventElevationM = volcanicMouthElevation(world.planet, event);
    }
}

// Smoothly interpolated per-vertex tangent elevation gradient (falls back to triangle gradient if unpopulated).
Vec3 sampleMacroGrad(const SpherePlanet& planet, const TriangleSample& tri, Vec3 u) {
    if (planet.macroGrad.size() == size_t(planet.grid->cells)) {
        const Vec3 g = planet.macroGrad[size_t(tri.v[0])] * tri.w[0]
                     + planet.macroGrad[size_t(tri.v[1])] * tri.w[1]
                     + planet.macroGrad[size_t(tri.v[2])] * tri.w[2];
        return g - u * dot(g, u);
    }
    const IcoGrid& grid = *planet.grid;
    const Vec3 p0 = grid.centre[size_t(tri.v[0])];
    const Vec3 e0 = grid.centre[size_t(tri.v[1])] - p0;
    const Vec3 e1 = grid.centre[size_t(tri.v[2])] - p0;
    const Vec3 n = cross(e0, e1);
    const double area2 = dot(n, n);
    if (area2 < 1e-18) return {};
    const double h0 = double(planet.elevation[size_t(tri.v[0])]);
    const Vec3 g = (cross(e1, n) * (double(planet.elevation[size_t(tri.v[1])]) - h0)
                  + cross(n, e0) * (double(planet.elevation[size_t(tri.v[2])]) - h0)) * (1.0 / (area2 * PlanetRadius));
    return g - u * dot(g, u);
}

// Stratified geological rock at `(depth, altitude)` driven by continuous barycentric basement weights
// (zero discrete 111 km Voronoi cell rock seams!) and true floor-modulo bedding locked to `sphereStrataWarp`.
// Limestone/chalk dissolution caves scale with local precipitation (Palmer 1991); volcanic arcs host lava tubes.
Material stratifiedRock(const SpherePlanet& planet, Basement basement, double orogenW, double arcW, double cratonW,
                        double strataWarp, Vec3 u, double depth, double altitude, double seaLevel, double caveFloor,
                        bool allowCaves, bool coastalCliff, double precip) {
    const double bedDepth = depth + strataWarp;
    if (basement == Basement::Primordial) return volcanicRock(planet.primitiveSilicaMassFraction);
    const double dither = 0.14 * gradientNoise3(planet.seed ^ 0x524f434bULL, u.x * 1400.0, u.y * 1400.0, u.z * 1400.0);
    if (cratonW + orogenW + arcW + dither < 0.28) return bedDepth < 40.0 ? Material::PillowLava : Material::Basalt;
    if (arcW + dither > 0.48 && arcW >= orogenW) {
        const double band = posMod(altitude + strataWarp, 48.0);
        if (allowCaves && band >= 15.0 && depth > 4.0 && depth < 34.0 && altitude > caveFloor + 2.0) {
            // Cylindrical volcanic lava tubes formed where two orthogonal 3D noise fields cross zero.
            const double t1 = gradientNoise3(planet.seed ^ 0x1a7a01ULL, u.x * 210000.0, u.y * 210000.0, u.z * 210000.0 + altitude * 0.06);
            const double t2 = gradientNoise3(planet.seed ^ 0x1a7a02ULL, u.x * 210000.0 + 7.3, u.y * 210000.0 - 4.1, u.z * 210000.0 + altitude * 0.06);
            if (t1 * t1 + t2 * t2 < 0.095 * 0.095) return Material::Air;
        }
        return band < 15.0 ? Material::Tuff : (band < 34.0 ? Material::Andesite : Material::Basalt);
    }

    if (orogenW + dither > 0.48 && altitude > seaLevel + 900.0) {
        const double band = posMod(altitude + strataWarp * 1.35, 90.0);
        if (band < 32.0) return Material::Gneiss;
        if (band < 58.0) return Material::Granite;
        return band < 74.0 ? Material::Quartzite : Material::Schist;
    }

    const double sedMat = std::clamp(planet.state.sedimentMaturity, 0.0, 1.0);
    const double carbMat = std::clamp(planet.state.carbonateShare, 0.0, 1.0);
    const bool hasChalk = planet.state.pelagicChalk > 0.25;
    if (sedMat > 0.05 && bedDepth < 165.0 * sedMat) {
        const double strataY = posMod(altitude + strataWarp, 54.0);
        const auto karstVoid = [&]() {
            if (!allowCaves || carbMat < 0.25 || altitude <= caveFloor + 4.0 || depth <= 5.0) return false;
            // Palmer (1991): carbonate dissolution scales with meteoric water recharge (dry desert -> rare caves,
            // humid karst -> active galleries and chambers).
            const double karstDrive = std::clamp((precip - 0.14) / 0.95, 0.0, 1.0) * carbMat;
            const double caveThresh = 0.78 - 0.26 * karstDrive;
            const double cave = gradientNoise3(planet.seed ^ 0xca7eULL, u.x * 180000.0, u.y * 180000.0, u.z * 180000.0 + altitude * 0.045);
            return cave > caveThresh;
        };
        if (hasChalk && coastalCliff && strataY > 14.0 && strataY < 34.0) {
            if (karstVoid()) return Material::Air;
            return Material::Chalk;
        }
        if (strataY < 18.0) return Material::Sandstone;
        if (strataY < 38.0) {
            if (carbMat < 0.20) return Material::Sandstone;
            if (karstVoid()) return Material::Air;
            return Material::Limestone;
        }
        return Material::Shale;
    }
    const double vein = gradientNoise3(planet.seed ^ 0x0e5eULL, u.x * 240000.0, u.y * 240000.0, u.z * 240000.0 + altitude * 0.08);
    if (vein > 0.68) return Material::OreVein;
    return (orogenW + dither > 0.45) ? Material::Gneiss : Material::Granite;
}

} // namespace

double sphereSnowCover(double tempK, double aboveSea, double slope, double precip) {
    if (aboveSea <= 0.0) return 0.0;
    const double coldSnow = std::clamp((272.65 - tempK) / 4.2, 0.0, 1.0);
    const double highSnow = std::clamp((273.65 - tempK) / 3.2, 0.0, 1.0)
                          * std::clamp((aboveSea - 1650.0) / 500.0, 0.0, 1.0);
    const double dryLimit = std::clamp((precip - 0.03) / 0.10, 0.35, 1.0);
    const double slopeShed = std::clamp((0.90 - slope) / 0.28, 0.0, 1.0);
    return std::max(coldSnow, highSnow) * dryLimit * slopeShed;
}

SphereTerrainColumn sampleSphereTerrain(const SpherePlanet& planet, Vec3 unitDir, int32_t* cellHint, double filterMeters) {
    const Vec3 u = normalized(unitDir);
    const IcoGrid& grid = *planet.grid;
    const TriangleSample tri = locateTriangle(grid, u, cellHint ? *cellHint : -1);
    if (cellHint) *cellHint = tri.v[0];

    const double macroElev = sampleField(planet.elevation, tri);
    const double geotherm = sampleField(planet.geotherm, tri);
    const double digFloor = sampleField(planet.digFloor, tri);
    const double meanTemp = sampleField(planet.temperature, tri);
    const double rawPrec = sampleField(planet.precipitation, tri);
    // Organic sub-110 km precipitation breakup (shared identically with GlobeMesh so desert/forest borders
    // never align with icosahedral lattice rows and ground & map match 1:1).
    const double precVar = 0.11 * gradientNoise3(planet.seed ^ 0x50524543ULL, u.x * 26.0, u.y * 26.0, u.z * 26.0)
                         + 0.05 * gradientNoise3(planet.seed ^ 0x50524544ULL, u.x * 68.0, u.y * 68.0, u.z * 68.0);
    const double meanPrec = std::clamp(rawPrec + precVar, 0.03, 3.0);
    const double magma = sampleField(planet.magmaShare, tri);

    // Pick dominant barycentric vertex for discrete telemetry `base`, while all rock/cliff transitions use continuous weights.
    const int dom = (tri.w[1] > tri.w[0] && tri.w[1] >= tri.w[2]) ? 1 : (tri.w[2] > tri.w[0] ? 2 : 0);
    const Basement base = planet.basement[size_t(tri.v[dom])];
    const double primordialSilica = base == Basement::Primordial
        ? primordialMeltSilica(planet.primitiveSilicaMassFraction, magma) : 0.0;
    const auto basementWeight = [&](Basement target) {
        return tri.w[0] * (planet.basement[size_t(tri.v[0])] == target ? 1.0 : 0.0)
             + tri.w[1] * (planet.basement[size_t(tri.v[1])] == target ? 1.0 : 0.0)
             + tri.w[2] * (planet.basement[size_t(tri.v[2])] == target ? 1.0 : 0.0);
    };
    const double orogenWeight = basementWeight(Basement::Orogen);
    const double arcWeight = basementWeight(Basement::Arc);
    const double cratonWeight = basementWeight(Basement::Craton);
    const double aboveSea = planet.surfaceWater > 0.0 ? (macroElev - planet.seaLevel) : (macroElev + 4000.0);
    const Vec3 macroGrad = sampleMacroGrad(planet, tri, u);
    const double divergence = sampleField(planet.divergence, tri);
    const double strainRate = sampleField(planet.strainRate, tri);
    const double felsicThick = tri.w[0] * (planet.felsic[size_t(tri.v[0])] / grid.area[size_t(tri.v[0])])
                             + tri.w[1] * (planet.felsic[size_t(tri.v[1])] / grid.area[size_t(tri.v[1])])
                             + tri.w[2] * (planet.felsic[size_t(tri.v[2])] / grid.area[size_t(tri.v[2])]);
    const bool hasLakes = planet.freshwaterLevel.size() == size_t(grid.cells);
    const bool hasPools = planet.marinePoolLevel.size() == size_t(grid.cells);
    const size_t dominant = size_t(tri.v[dom]);
    const double pool = hasPools ? planet.marinePoolLevel[dominant] : DryWaterLevel;
    const bool marinePool = pool != DryWaterLevel;
    const double standing = marinePool ? pool : hasLakes ? planet.freshwaterLevel[dominant] : DryWaterLevel;
    double standingShare = 0.0;
    if (standing != DryWaterLevel) {
        for (size_t k = 0; k < 3; ++k) {
            const size_t i = size_t(tri.v[k]);
            const double level = marinePool ? planet.marinePoolLevel[i] : planet.freshwaterLevel[i];
            if (level == standing) standingShare += tri.w[k];
        }
    }
    const bool oceanConnected = planet.surfaceWater > 0.0 && standingShare <= 0.5
        && (planet.oceanMask.empty() ? true : sampleField(planet.oceanMask, tri) > 0.30);

    const double erosionMat = (planet.surfaceWater > 0.0 && base != Basement::Primordial)
        ? std::clamp(planet.state.sedimentMaturity, 0.0, 1.0) : 0.0;
    SphereReliefSample relief = sampleSphereRelief({
        planet.seed, u, aboveSea, macroGrad, orogenWeight, arcWeight, cratonWeight, meanPrec, meanTemp, filterMeters,
        divergence, strainRate, felsicThick, oceanConnected, magma, erosionMat,
    });
    const ImpactRelief impRelief = evaluateImpactRelief(planet.craters, u, filterMeters, planet.seed, planet.time);
    relief.offset += impRelief.offset;
    const double impSlope = length(impRelief.grad);
    if (impSlope > 1e-4) {
        relief.slope = std::sqrt(relief.slope * relief.slope + impSlope * impSlope);
    }

    const VolcanicRelief volcanic = volcanicReliefAt(planet, tri, u, filterMeters);
    if (volcanic.riseM > 0.0) {
        relief.offset += volcanic.riseM;
        relief.slope = std::sqrt(relief.slope * relief.slope + volcanic.slope * volcanic.slope);
    }
    const double ground = macroElev + relief.offset;
    const double relSea = planet.surfaceWater > 0.0 ? (ground - planet.seaLevel) : (ground + 4000.0);
    // Full signed lapse rate so carved valleys warm naturally & match GlobeMesh 1:1, plus cooling impact melt heat.
    const double localTemp = meanTemp - 0.0065 * relief.offset + impRelief.residualHeatK;
    const double warp = sphereStrataWarp(planet.seed, u);

    // Slope- & source-rock-aware surface cover (Heimsath et al. 1997): hard crystalline bedrock weathers
    // slowly into thin scree/gravel, soft shale produces clay/silt, sandstone sheds quartz sand, cliffs bare rock.
    const Material sourceRock = base == Basement::Primordial ? volcanicRock(primordialSilica)
        : stratifiedRock(planet, base, orogenWeight, arcWeight, cratonWeight,
                         warp, u, 2.0, ground - 2.0, planet.seaLevel, planet.seaLevel, false, false, meanPrec);
    const bool hardCrystalline = sourceRock == Material::Quartzite || sourceRock == Material::Granite
                              || sourceRock == Material::Gneiss;
    const bool softArgillaceous = sourceRock == Material::Shale || sourceRock == Material::Mudstone;
    const bool carbonateRock = sourceRock == Material::Limestone || sourceRock == Material::Chalk;
    const bool volcanicSource = sourceRock == Material::Basalt || sourceRock == Material::Andesite
                           || sourceRock == Material::Tuff;

    double rockSlope = relSea > 1100.0 ? 0.56 : 0.70;
    if (hardCrystalline) rockSlope -= 0.08;
    else if (carbonateRock) rockSlope -= 0.06;
    const bool bareRock = relief.slope > rockSlope;
    const bool coastalCliff = oceanConnected && relSea > 1.5 && relSea < 130.0 && relief.slope > 0.52 && cratonWeight > 0.45;
    const double snowW = (magma <= 0.35 && (!oceanConnected || relSea > 0.0))
        ? sphereSnowCover(localTemp, std::max(0.0, relSea), relief.slope, meanPrec) : 0.0;

    const double lithCoverScale = hardCrystalline ? 0.68
                                : softArgillaceous ? 1.24
                                : carbonateRock ? 0.74
                                : 1.0;
    double cover = magma > 0.35 ? 1.2
                 : (oceanConnected && relSea < -2.0) ? 1.5
                 : bareRock ? 0.0
                 : (oceanConnected && relSea < 4.5 && relief.slope < 0.38) ? 2.2
                 : std::clamp((2.5 - std::max(0.0, relSea) / 1800.0 - relief.slope * 2.1) * lithCoverScale, 0.25, 2.8);
    if (snowW > 0.45) cover = std::max(cover, 1.4 * snowW);

    const double bio = std::clamp(planet.state.landFlora, 0.0, 1.0);
    Material surf = bio > 0.25 ? Material::Soil : Material::Regolith;
    double primordialCrust = 0.0;
    double primordialExposure = 1.0;
    if (base == Basement::Primordial) {
        surf = sourceRock;
        if (magma > 0.35) {
            primordialExposure = primordialMeltExposure(planet.seed, u, magma);
            if (primordialExposure >= 0.5) surf = moltenMaterial(surf);
            else primordialCrust = primordialCrustDepth(magma);
            cover = primordialCrust;
        } else if (oceanConnected && relSea <= 0.0) {
            surf = relief.slope > 0.55 ? sourceRock : Material::Silt;
            cover = relief.slope > 0.55 ? 0.0 : 0.35;
        } else if (relief.slope < 0.36) {
            surf = Material::Regolith;
            cover = 0.45;
        } else {
            cover = 0.0;
        }
    } else if (oceanConnected && relSea <= 0.0) {
        const double depth = -relSea;
        const double shelfPatchShare = std::clamp((36.0 - depth) / 16.0, 0.0, 1.0);
        double patch = 0.0;
        if (shelfPatchShare > 0.0) {
            // Patchy sediment veneer around reef outcrops (Cochrane & Greene 2009, credits/coasts.md).
            // Fixed world scales keep the same deposits when mesh detail or camera position changes.
            const Vec3 pockets = u * (PlanetRadius / 3.2);
            const Vec3 patches = u * (PlanetRadius / 13.0);
            patch = std::clamp(1.65 * (
                0.62 * gradientNoise3(planet.seed ^ 0x56454e454552ULL, pockets.x, pockets.y, pockets.z)
                + 0.38 * gradientNoise3(planet.seed ^ 0x4445504f534954ULL, patches.x, patches.y, patches.z)), -1.0, 1.0);
        }
        const double exposureSlope = 0.65 + 0.28 * shelfPatchShare * patch;
        if (relief.slope > exposureSlope) {
            surf = stratifiedRock(planet, base, orogenWeight, arcWeight, cratonWeight, warp, u, 1.0,
                                  ground, planet.seaLevel, planet.seaLevel, false, false, meanPrec);
            cover *= 1.0 - shelfPatchShare;
        } else {
            surf = depth < 18.0 + 5.0 * patch ? Material::Sand : Material::Silt;
            cover = std::max(cover, 0.25);
        }
    } else if (snowW > 0.45) {
        surf = (relSea > 2650.0 && relief.slope < 0.55) ? Material::Ice : Material::Snow;
    } else if (bareRock || coastalCliff) {
        cover = 0.0;
        surf = (impRelief.meltSheet > 0.45)
            ? Material::Basalt
            : stratifiedRock(planet, base, orogenWeight, arcWeight, cratonWeight, warp, u, 0.5, ground, planet.seaLevel, planet.seaLevel, false, coastalCliff, meanPrec);
    } else if (impRelief.meteoriteCore > 0.45) {
        cover = std::min(cover, 0.35);
        surf = impRelief.meteoriteCoreKind == ImpactorKind::Iron ? Material::IronFormation
             : impRelief.meteoriteCoreKind == ImpactorKind::Comet ? Material::Ice
             : Material::Peridotite;
    } else if (impRelief.meltSheet > 0.55) {
        cover = std::min(cover, 0.5);
        surf = impRelief.residualHeatK > 45.0 ? Material::Magma : ((relief.slope > 0.30) ? Material::Quartzite : Material::Basalt);
    } else if (impRelief.ejecta > 0.45) {
        surf = (relief.slope > 0.34) ? Material::Scree : Material::Gravel;
    } else if (oceanConnected && relSea < 4.5 && relief.slope < 0.36) {
        surf = Material::Sand;
    } else if (!oceanConnected && relSea < -12.0 && meanPrec < 0.72) {
        // Dry sub-sea endorheic salt-pan / desert basin floor (Dead Sea / Afar / Badwater aesthetic).
        surf = relief.slope > 0.42 ? Material::Regolith : Material::Sand;
    } else if (relief.dune > 0.15 || meanPrec < 0.40) {
        surf = relief.slope > 0.45 ? Material::Regolith : Material::Sand;
    } else if (relSea > 1350.0 || (relSea > 650.0 && relief.slope > 0.42)) {
        surf = (relief.slope > 0.46 || hardCrystalline) ? Material::Scree : Material::Till;
    } else if (hardCrystalline && relief.slope > 0.36) {
        surf = relief.slope > 0.48 ? Material::Scree : Material::Gravel;
    } else if (volcanicSource && meanPrec < 0.58 && relief.slope > 0.30) {
        surf = relief.slope > 0.44 ? Material::Scree : Material::Regolith;
    } else if (sourceRock == Material::Sandstone && (meanPrec < 0.56 || relief.slope > 0.32)) {
        surf = Material::Sand;
    } else if (softArgillaceous && relief.slope < 0.24 && meanPrec > 0.50) {
        surf = (relief.valley > 0.35 || meanPrec > 0.78) ? Material::Clay : Material::Silt;
    } else if (relief.valley > 0.48 && relief.slope < 0.28 && meanPrec > 0.38) {
        surf = bio > 0.25 ? (meanPrec > 0.72 ? Material::Moss : Material::Soil) : Material::Silt;
    } else if (meanPrec > 0.92 && bio > 0.25) {
        surf = Material::Moss;
    }

    if (volcanic.riseM > 20.0 && (snowW <= 0.45 || volcanic.slope > 0.5)) {
        cover = std::min(cover, 0.4);
        surf = volcanic.silicic && posMod(ground + warp, 48.0) < 15.0 ? Material::Tuff
             : volcanic.silicic ? Material::Andesite : Material::Basalt;
    }

    double riverDischarge = 0.0;
    double freshwaterLevel = DryWaterLevel;
    if (planet.surfaceWater > 0.0) {
        riverDischarge = planet.riverDischarge.size() == size_t(grid.cells) ? sampleField(planet.riverDischarge, tri) : 0.0;
        // A standing body has a constant head. Interpolating it with a channel or with another
        // lake would slope its surface. The procedural ground still defines the local shoreline.
        if (standingShare > 0.5) {
            if (standing > ground + 0.10) freshwaterLevel = standing;
        } else if (planet.riverLevel.size() == size_t(grid.cells) && relief.valley > 0.52 && riverDischarge > 5e9) {
            double weight = 0.0;
            for (int k = 0; k < 3; ++k) {
                if (planet.riverLevel[size_t(tri.v[k])] != DryWaterLevel) weight += tri.w[k];
            }
            if (weight > 0.5) {
                // Anchor river stage to the locally carved valley floor (Leopold & Maddock hydraulic geometry)
                // instead of coarse 110 km macro elevation so rivers never float above hillsides, and meet
                // seaLevel seamlessly at river mouths with zero 0.5 m cliff cutoff.
                const double tValley = std::clamp((relief.valley - 0.52) / 0.26, 0.0, 1.0);
                const double smoothV = tValley * tValley * (3.0 - 2.0 * tValley);
                const double channelDepth = std::clamp(0.45 + 0.65 * std::log10(riverDischarge / 5e9 + 1.0), 0.45, 4.2) * smoothV;
                if (channelDepth > 0.15) {
                    double channel = ground + channelDepth;
                    if (oceanConnected && ground < planet.seaLevel + 0.15) {
                        channel = std::max(channel, planet.seaLevel + 0.02);
                    }
                    if (!oceanConnected || ground >= planet.seaLevel - 0.15) {
                        freshwaterLevel = channel;
                    }
                }
            }
        }
    }

    SphereTerrainColumn column{ground, ground - cover, cover, planet.seaLevel, geotherm, digFloor, surf, base,
                               orogenWeight, arcWeight, cratonWeight, warp, relief.slope, relief.valley, relief.ridge,
                               oceanConnected, localTemp, meanPrec, freshwaterLevel, riverDischarge, marinePool && standingShare > 0.5,
                               volcanic.riseM, volcanic.silicic};
    column.primordialSilicaMassFraction = primordialSilica;
    column.primordialMeltFraction = base == Basement::Primordial ? magma : 0.0;
    column.primordialExposure = base == Basement::Primordial ? primordialExposure : 0.0;
    column.primordialCrustM = primordialCrust;
    column.impactHeatK = impRelief.residualHeatK;
    if (!planet.volcanicDeposits) return column;
    column.volcanicDeposit = volcanicFlowDepositAt(planet, u, filterMeters);
    column.preVolcanicSurface = surf;
    column.preVolcanicCoverM = cover;
    auto& deposit = column.volcanicDeposit;
    if ((surf == Material::Snow || surf == Material::Ice) && deposit.iceMeltM > 0.0) {
        deposit.iceMeltM = std::min(deposit.iceMeltM, cover);
        column.ground -= deposit.iceMeltM;
        column.cover -= deposit.iceMeltM;
        column.preVolcanicCoverM = column.cover;
        if (column.cover <= 0.001) column.preVolcanicSurface = column.surface = sourceRock;
    }
    const double thickness = deposit.lavaM + deposit.pyroclastM;
    if (thickness > 0.0) {
        column.ground += thickness;
        column.rock = column.ground;
        column.cover = 0.0;
        column.surface = deposit.surfaceMaterial;
    } else if (deposit.contactSeconds > 0.0) {
        column.surface = volcanicContactMaterial(surf, ground, column);
    }
    if (deposit.contactSeconds > 0.0) {
        const Material contact = deposit.contactBaseM > 0.005 && deposit.pyroclastMaterial != Material::Air
            ? deposit.pyroclastMaterial : surf;
        deposit.alterationDepthM = volcanicContactDepth(contact, deposit.contactSeconds, deposit.contactTemperatureK);
    }
    return column;
}

Material volcanicContactMaterial(Material material, double altitude, const SphereTerrainColumn& column) {
    const auto& deposit = column.volcanicDeposit;
    const double depth = column.ground - (deposit.lavaM + deposit.pyroclastM) + deposit.contactBaseM - altitude;
    return volcanicContactAt(material, depth, deposit.contactSeconds, deposit.contactTemperatureK);
}

namespace {

Material depositMaterialAt(const VolcanicDepositSample& deposit, double depthFromTop) {
    const bool lavaOnTop = deposit.surfaceMaterial == deposit.lavaMaterial;
    if (lavaOnTop) return depthFromTop < deposit.lavaM ? deposit.lavaMaterial : deposit.pyroclastMaterial;
    return depthFromTop < deposit.pyroclastM ? deposit.pyroclastMaterial : deposit.lavaMaterial;
}

Material edificeMaterialAt(const SphereTerrainColumn& column, double altitude) {
    if (!column.volcanicSilicic) return Material::Basalt;
    return posMod(altitude + column.strataWarp, 48.0) < 15.0 ? Material::Tuff : Material::Andesite;
}

Material primordialRockAt(const SphereTerrainColumn& col, double depth) {
    const Material rock = volcanicRock(col.primordialSilicaMassFraction);
    return depth >= col.primordialCrustM && col.primordialMeltFraction > 0.35 ? moltenMaterial(rock) : rock;
}

} // namespace

Material sphereSolidAt(const SpherePlanet& planet, const SphereTerrainColumn& col, Vec3 u, double altitude) {
    if (altitude > col.ground) return Material::Air;
    const double depositM = col.volcanicDeposit.lavaM + col.volcanicDeposit.pyroclastM;
    const double depth = col.ground - depositM - altitude;
    if (depth < 0.0)
        return volcanicContactMaterial(depositMaterialAt(col.volcanicDeposit, col.ground - altitude), altitude, col);
    if (depth >= col.digFloor) return Material::Peridotite;
    const double cover = depositM > 0.0 ? col.preVolcanicCoverM : col.cover;
    const Material surface = depositM > 0.0 ? col.preVolcanicSurface : col.surface;
    if (depth < cover) return volcanicContactMaterial(surface, altitude, col);
    if (col.basement == Basement::Primordial) return primordialRockAt(col, depth);
    if (depth < col.volcanicRise) return volcanicContactMaterial(edificeMaterialAt(col, altitude), altitude, col);
    const bool coastalCliff = col.oceanConnected && col.ground > col.seaLevel + 1.5 && col.ground < col.seaLevel + 130.0
                           && col.slope > 0.52 && col.cratonWeight > 0.45;
    const double caveFloor = std::max(col.oceanConnected ? col.seaLevel : -1e5, col.freshwaterLevel);
    const Material rock = stratifiedRock(planet, col.basement, col.orogenWeight, col.arcWeight, col.cratonWeight,
                                        col.strataWarp, u, depth, altitude, col.seaLevel, caveFloor, true, coastalCliff, col.precipitation);
    return volcanicContactMaterial(rock, altitude, col);
}

Material sphereBedrockAt(const SpherePlanet& planet, const SphereTerrainColumn& col, Vec3 u) {
    if (col.volcanicDeposit.lavaM + col.volcanicDeposit.pyroclastM >= 0.001) return col.surface;
    const double depth = std::max(col.cover + 0.5, 1.0);
    if (depth >= col.digFloor) return Material::Peridotite;
    if (col.basement == Basement::Primordial) return voxelLithology(primordialRockAt(col, depth));
    if (depth < col.volcanicRise) return col.volcanicSilicic ? Material::Andesite : Material::Basalt;
    const double altitude = col.ground - depth;
    if (depth < col.volcanicRise) return volcanicContactMaterial(edificeMaterialAt(col, altitude), altitude, col);
    const bool coastalCliff = col.oceanConnected && col.ground > col.seaLevel + 1.5 && col.ground < col.seaLevel + 130.0
                           && col.slope > 0.52 && col.cratonWeight > 0.45;
    const double caveFloor = std::max(col.oceanConnected ? col.seaLevel : -1e5, col.freshwaterLevel);
    const Material rock = stratifiedRock(planet, col.basement, col.orogenWeight, col.arcWeight, col.cratonWeight,
                                        col.strataWarp, u, depth, altitude, col.seaLevel, caveFloor, false, coastalCliff, col.precipitation);
    return volcanicContactMaterial(rock, altitude, col);
}

SphereWorld makeSphereWorld(uint64_t seed, double ageYears, int icoLevel, int spectralT, Workers* workers) {
    SphereWorld world;
    world.planet = evolveSpherePlanet(seed, ageYears, icoLevel, workers);
    world.geoSites = extractGeoSites(world.planet);
    world.air = makeSpectralAir(world.planet, spectralT);
    world.instant = Instant{.epoch = J2000, .seconds = 86400.0 * 172.0, .age = ageYears};
    world.air.timeSeconds = world.instant.seconds;
    world.sky = skyAt(world.instant);
    world.volcanicFlows.initialized = true;
    world.volcanicFlows.solvedSeconds = world.instant.seconds;
    // 3-day nonlinear T42 spin-up in CFL-safe 2-hour steps rolls moisture & vorticity into organic cyclone spirals.
    for (int s = 0; s < 36; ++s) {
        advanceVolcanicForcing(world.air, world.planet, world.geoSites, world.instant.seconds, 2.0 * 3600.0);
        advanceVolcanicFlows(world, world.instant.seconds + 2.0 * 3600.0, 4096);
        const auto stepImp = activeImpactEvents(world.planet, world.instant.seconds);
        injectImpactEjectaDust(world.air, world.planet, stepImp, 2.0 * 3600.0);
        stepSpectralAir(world.air, world.planet, world.instant, 2.0 * 3600.0, workers);
        world.instant.seconds += 2.0 * 3600.0;
    }
    // Couple live baroclinic SpectralAir winds directly back into ocean gyres, upwelling, SST & climate precipitation.
    if (world.planet.surfaceWater > 0.0) {
        finalizeSphereClimate(world.planet, &world.air, workers);
        syncSpectralAirSurface(world.air, world.planet);
    }
    world.air.timeSeconds = world.instant.seconds;
    world.sky = skyAt(world.instant);
    refreshGeoEvents(world);
    world.activeImpacts = activeImpactEvents(world.planet, world.instant.seconds);
    updateTsunamis(world);
    return world;
}

bool advanceSphereWorld(SphereWorld& world, double calendarSeconds, int maxAirSteps) {
    constexpr double SecondsPerYear = 365.2422 * 86400.0;
    const double prev = world.instant.seconds;
    const double target = std::max(prev, calendarSeconds);
    world.instant.seconds = target;
    world.sky = skyAt(world.instant);
    bool geologyChanged = false;
    const double dtYears = (target - prev) / SecondsPerYear;
    if (dtYears > 0.0 && stepSpherePlanet(world.planet, dtYears)) {
        syncSpectralAirSurface(world.air, world.planet);
        world.geoSites = extractGeoSites(world.planet);
        geologyChanged = true;
    }
    // Every path to the same calendar time consumes the same complete weather intervals.
    // Leave partial intervals and any catch-up beyond this call's budget on the calendar.
    const int limit = std::max(0, maxAirSteps);
    for (int done = 0; done < limit && target - world.air.timeSeconds >= WeatherStepSeconds; ++done) {
        const Instant sub{.epoch = world.instant.epoch, .seconds = world.air.timeSeconds, .age = world.instant.age};
        advanceVolcanicForcing(world.air, world.planet, world.geoSites, sub.seconds, WeatherStepSeconds);
        const auto stepImp = activeImpactEvents(world.planet, sub.seconds);
        injectImpactEjectaDust(world.air, world.planet, stepImp, WeatherStepSeconds);
        stepSpectralAir(world.air, world.planet, sub, WeatherStepSeconds);
    }
    refreshGeoEvents(world);
    world.activeImpacts = activeImpactEvents(world.planet, world.instant.seconds);
    updateTsunamis(world, geologyChanged);
    return geologyChanged;
}

Vec3 findSphereSpawn(const SphereWorld& world, Workers* workers) {
    const SpherePlanet& planet = world.planet;
    const IcoGrid& grid = *planet.grid;
    const bool hasOcean = planet.surfaceWater > 0.0;

    auto evalChunk = [&](int32_t begin, int32_t end) -> std::pair<double, int32_t> {
        double chunkBest = -1e30;
        int32_t chunkIdx = begin;
        for (int32_t c = begin; c < end; ++c) {
            const double lat = std::abs(grid.centre[size_t(c)].z);
            if (!hasOcean) {
                // Hadean magma ocean: spawn over a hot glowing magma field near the equator/mid-latitudes.
                const double magma = double(planet.magmaShare[size_t(c)]);
                const double exposed = primordialMeltExposed(planet.seed, grid.centre[size_t(c)], magma) ? 700.0 : 0.0;
                const double score = magma * 1200.0 - std::abs(lat - 0.35) * 400.0 - exposed;
                if (score > chunkBest) chunkBest = score, chunkIdx = c;
                continue;
            }
            const double h = double(planet.elevation[size_t(c)]) - planet.seaLevel;
            if (h < -140.0 || h > 420.0) continue;
            bool nearSea = false;
            double maxDiff = 0;
            const uint8_t deg = grid.degree[size_t(c)];
            for (uint8_t k = 0; k < deg; ++k) {
                const int32_t nb = grid.neighbors[size_t(c)][k];
                const double nh = double(planet.elevation[size_t(nb)]) - planet.seaLevel;
                if (nh <= 0) nearSea = true;
                maxDiff = std::max(maxDiff, std::abs(nh - h));
            }
            int32_t hint = c;
            const SphereTerrainColumn col = sampleSphereTerrain(planet, grid.centre[size_t(c)], &hint);
            const double realH = col.ground - planet.seaLevel;
            const double minLandH = planet.tectonics.nucleated ? 8.0 : 1.5;
            if (realH < minLandH || realH > 380.0 || col.slope > 0.32 || col.freshwaterLevel > col.ground) continue;
            const double prec = double(planet.precipitation[size_t(c)]);
            const double temp = double(planet.temperature[size_t(c)]);
            const double lush = std::clamp((prec - 0.35) / 0.65, 0.0, 1.0);
            const double mild = exact::exp(-exact::pow((temp - 289.0) / 14.0, 2.0));
            const double lowBonus = exact::exp(-exact::pow((realH - 75.0) / 120.0, 2.0));
            const double flatBonus = std::max(0.0, 1.0 - col.slope * 3.0) * 140.0;
            const double score = (nearSea ? 650.0 : 0.0) + std::min(maxDiff, 850.0) * 0.75
                               + lush * 320.0 + mild * 240.0 + lowBonus * 180.0 + flatBonus
                               - std::abs(lat - 0.52) * 700.0;
            if (score > chunkBest) chunkBest = score, chunkIdx = c;
        }
        return {chunkBest, chunkIdx};
    };

    int32_t best = 0;
    double bestScore = -1e30;
    if (workers && grid.cells >= 4096) {
        constexpr int32_t Chunk = 1024;
        const int numChunks = (grid.cells + Chunk - 1) / Chunk;
        std::vector<std::pair<double, int32_t>> results(size_t(numChunks), {-1e30, 0});
        workers->parallelFor(numChunks, [&](int cb, int ce) {
            for (int ch = cb; ch < ce; ++ch) {
                const int32_t start = int32_t(ch) * Chunk;
                const int32_t stop = std::min(grid.cells, start + Chunk);
                results[size_t(ch)] = evalChunk(start, stop);
            }
        }, 1);
        for (const auto& [sc, idx] : results) {
            if (sc > bestScore) bestScore = sc, best = idx;
        }
    } else {
        std::tie(bestScore, best) = evalChunk(0, grid.cells);
    }
    if (bestScore < -1e29 && hasOcean) {
        double bestH = -1e30;
        for (int32_t c = 0; c < grid.cells; ++c) {
            const double h = double(planet.elevation[size_t(c)]) - planet.seaLevel;
            if (h > bestH) bestH = h, best = c;
        }
    }
    return grid.centre[size_t(best)];
}

double sphereWaterSurface(const SphereTerrainColumn& column) {
    const double ocean = column.oceanConnected && column.seaLevel > column.ground ? column.seaLevel : DryWaterLevel;
    const double fresh = column.freshwaterLevel > column.ground ? column.freshwaterLevel : DryWaterLevel;
    return std::max(ocean, fresh);
}

SphereSample sampleSphereSurface(const SphereWorld& world, Vec3 unitDir, int32_t* cellHint) {
    const Vec3 u = normalized(unitDir);
    const SphereTerrainColumn col = sampleSphereTerrain(world.planet, u, cellHint);
    return sampleSphere(world, u * (PlanetRadius + col.ground), cellHint, &col);
}

SphereSample sampleSphere(const SphereWorld& world, Vec3 ecefPos, int32_t* cellHint,
                          const SphereTerrainColumn* precomputedCol) {
    const double r = length(ecefPos);
    const Vec3 u = r > 1e-12 ? ecefPos * (1.0 / r) : Vec3{0, 0, 1};
    const double altitude = r - PlanetRadius;
    const SphereTerrainColumn col = precomputedCol
        ? *precomputedCol
        : sampleSphereTerrain(world.planet, u, cellHint);
    const double airHeight = std::max(altitude, sphereWaterSurface(col));
    const AirSample air = sampleSpectralAirAt(world.air, u, airHeight - weatherDatum(world.planet),
                                             world.activeEvents, world.instant.seconds);
    // Topocentric Sun and Moon directions from ecefPos match sunCoverage() and moonAngularRadius() exactly (DREV-030).
    const Vec3 sunDir = normalized(world.sky.sun - ecefPos);
    const Vec3 moonDir = moonDirection(world.sky, ecefPos);

    SphereSample s;
    s.unitDir = u;
    s.altitude = altitude;
    s.latitude = exact::asin(std::clamp(u.z, -1.0, 1.0));
    s.longitude = exact::atan2(u.y, u.x);
    s.groundHeight = col.ground;
    s.rockHeight = col.rock;
    s.seaLevel = world.planet.seaLevel;
    s.freshwaterLevel = col.freshwaterLevel;
    s.riverDischarge = col.riverDischarge;
    const double oceanDepth = col.oceanConnected ? std::max(0.0, world.planet.seaLevel - col.ground) : 0.0;
    const double freshDepth = col.freshwaterLevel > col.ground ? (col.freshwaterLevel - col.ground) : 0.0;
    s.waterDepth = std::max(oceanDepth, freshDepth);
    s.geotherm = col.geotherm;
    s.digFloor = col.digFloor;
    s.surface = col.surface;
    s.basement = col.basement;
    const TriangleSample tri = locateTriangle(*world.planet.grid, u, cellHint ? *cellHint : -1);
    const int32_t cell = tri.v[0];
    s.plateVelocity = world.planet.velocity[size_t(cell)];
    s.divergence = sampleField(world.planet.divergence, tri);
    s.mantleTemp = sampleMantleAt(world.planet.mantle, u).temp;
    s.magmaShare = sampleField(world.planet.magmaShare, tri);
    s.primordialSilicaMassFraction = col.primordialSilicaMassFraction;
    s.volcanicDeposit = col.volcanicDeposit;
    s.dayHours = world.planet.mantle.dayHours;
    const bool inOcean = col.oceanConnected && altitude <= world.planet.seaLevel;
    const bool inFresh = !inOcean && col.freshwaterLevel > col.ground && altitude <= col.freshwaterLevel;
    s.material = altitude > col.ground
        ? ((inOcean || inFresh) ? Material::Water : Material::Air)
        : sphereSolidAt(world.planet, col, u, altitude);

    s.wind = air.wind;
    const double heatFade = col.impactHeatK > 0.0
        ? exact::exp(-std::max(0.0, altitude - col.ground) / 35.0)
        : 0.0;
    s.temperature = air.temperature + col.impactHeatK * heatFade;
    s.pressure = air.pressure;
    s.seaLevelPressure = air.seaLevelPressure;
    s.humidity = air.humidity;
    s.precipitation = air.precipitation;
    s.snowShare = air.snowShare;
    s.snowpack = air.snowpack;
    s.soilMoisture = air.soilMoisture;
    s.surfaceWater = air.surfaceWater;
    s.cloudCover = air.cloudCover;
    s.dust = air.dust;
    s.volcanicAshOpticalDepth = air.volcanicAshOpticalDepth;
    const size_t nCells = size_t(world.planet.grid->cells);
    const bool hasOceanFields = world.planet.surfaceWater > 0.0
                             && world.planet.seaSurfaceTemp.size() == nCells
                             && world.planet.oceanCurrent.size() == nCells
                             && world.planet.oceanUpwelling.size() == nCells;
    const bool overOcean = col.oceanConnected && col.ground <= world.planet.seaLevel;
    s.salinity = inOcean
        ? (world.planet.oceanSalinity.size() == nCells ? sampleField(world.planet.oceanSalinity, tri) : world.planet.salinity)
        : ((inFresh && col.marinePool) ? world.planet.salinity : 0.0);
    if (hasOceanFields && overOcean) {
        const Vec3 cur = world.planet.oceanCurrent[size_t(tri.v[0])] * tri.w[0]
                       + world.planet.oceanCurrent[size_t(tri.v[1])] * tri.w[1]
                       + world.planet.oceanCurrent[size_t(tri.v[2])] * tri.w[2];
        s.oceanCurrent = cur - u * dot(cur, u);
        s.seaSurfaceTemp = sampleField(world.planet.seaSurfaceTemp, tri);
        s.oceanUpwelling = sampleField(world.planet.oceanUpwelling, tri);
        s.seaIce = world.planet.seaIce.size() == nCells ? std::clamp(sampleField(world.planet.seaIce, tri), 0.0, 1.0) : 0.0;
    } else {
        s.oceanCurrent = {};
        s.seaSurfaceTemp = hasOceanFields ? sampleField(world.planet.seaSurfaceTemp, tri) : air.temperature;
        s.oceanUpwelling = 0.0;
        s.seaIce = 0.0;
    }

    if (!overOcean && freshDepth > 0.05) {
        const double meanTempC = world.planet.temperature.size() == nCells
            ? (sampleField(world.planet.temperature, tri) - 273.15)
            : (air.temperature - 273.15);
        const FreshwaterIce fIce = freshwaterIceState(
            air.temperature - 273.15, meanTempC, col.riverDischarge, freshDepth, col.marinePool);
        s.freshwaterIce = fIce.cover;
        s.freshwaterIceThicknessM = fIce.thicknessM;
    }

    s.geoEvents = summarizeGeoEvents(world.activeEvents, u);
    s.impacts = summarizeImpacts(world.planet, world.activeImpacts, u);
    s.gravity = u * (-GravityAccel);
    s.sunDir = sunDir;
    s.moonDir = moonDir;
    s.solarIrradiance = insolation(world.sky, u) * volcanicSunTransmissionAt(
        world.air, world.visibleEruptions, u, airHeight, sunDir, world.instant.seconds);
    return s;
}

void sampleSphereBlock(const SpherePlanet& planet, const TangentAnchor& anchor,
                       double originX, double originY, double originZ, double step,
                       int countX, int countY, int countZ, Material* out) {
    int32_t hint = -1;
    for (int z = 0; z < countZ; ++z) {
        const double lz = originZ + (double(z) + 0.5) * step;
        for (int x = 0; x < countX; ++x) {
            const double lx = originX + (double(x) + 0.5) * step;
            const Vec3 u = normalized(anchor.up * anchor.radius + anchor.east * lx + anchor.south * lz);
            const SphereTerrainColumn col = sampleSphereTerrain(planet, u, &hint);
            for (int y = 0; y < countY; ++y) {
                const double alt = originY + (double(y) + 0.5) * step;
                out[(size_t(y) * size_t(countZ) + size_t(z)) * size_t(countX) + size_t(x)] =
                    sphereSolidAt(planet, col, u, alt);
            }
        }
    }
}

void sampleSphereBlock(const SphereWorld& world, const TangentAnchor& anchor,
                       double originX, double originY, double originZ, double step,
                       int countX, int countY, int countZ, Material* out) {
    sampleSphereBlock(world.planet, anchor, originX, originY, originZ, step, countX, countY, countZ, out);
}

} // namespace derivean::sim
