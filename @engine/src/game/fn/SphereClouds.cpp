// Cohesive mesoscale 32x32 (384 km) tangent cloud & weather projector (~445 lines):
// Bridges global T42 SpectralAir circulation with wind-advected mesoscale fronts/dry-slots, local orographic
// lift & foehn rain shadows (wind · ∇terrain), physically separated WMO cloud regimes, seamless base-to-tropopause
// Cumulonimbus supercells, and downwind-sheared ice anvils (incus).
#include "game/fn/SphereClouds.hpp"
#include "terrain/fn/Terrain.hpp"

#include "core/fn/Noise.hpp"
#include "geometry/fn/TangentAnchor.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "volcanism/fn/VolcanicAsh.hpp"
#include "weather/constant/SnowLadder.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/SpectralAir.hpp"
#include "weather/type/CloudGenus.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean {
namespace {

constexpr int GridCells = 32;
constexpr double CellMetres = 12000.0;
constexpr double GridSpan = double(GridCells) * CellMetres; // 384 km x 384 km
constexpr double LapseRate = 0.0065; // K/m standard tropospheric lapse rate

core::Vec2 rotate2D(double x, double z, double rad) {
    const double c = std::cos(rad);
    const double s = std::sin(rad);
    return {x * c - z * s, x * s + z * c};
}

double smoothstep(double edge0, double edge1, double x) {
    const double t = std::clamp((x - edge0) / std::max(1e-9, edge1 - edge0), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

struct CellSample {
    geometry::Vec3 uDir{};
    weather::AirSample air{};
    geometry::Vec3 wind{};
    double ground{};
    double macroElev{};
    double climateT{};
};

struct AnvilSeed {
    int x{}, z{};
    double base{}, top{};
    double dirX{}, dirZ{};
    double strength{};
};

} // namespace

CloudProjection projectSphereClouds(
    const planet::Planet& planet,
    const weather::SpectralAir& airState,
    const geometry::TangentAnchor& anchor,
    double centerX,
    double centerZ,
    double calendarSeconds,
    core::Workers* pool,
    std::span<const seismology::GeoEvent> events,
    const volcanism::VolcanicFlowState* flowState) {
    CloudProjection proj;
    // Snap projection center to the player's current 12 km cell so the 384 km domain stays centered without jitter.
    const double snapX = std::floor(centerX / CellMetres) * CellMetres;
    const double snapZ = std::floor(centerZ / CellMetres) * CellMetres;
    proj.origin = {snapX - 0.5 * GridSpan, snapZ - 0.5 * GridSpan};
    proj.time = calendarSeconds;

    weather::CloudField& field = proj.field;
    const size_t total = size_t(GridCells) * GridCells;
    const planet::PlanetSummary pSum = planet::planetMeta(planet);
    const bool hasOcean = pSum.hasOcean;
    const double sea = pSum.weatherDatumM;

    field.size = GridCells;
    field.cell = CellMetres;
    field.span = GridSpan;
    field.seaLevel = sea;
    field.hazeThickness = 2200.0;

    for (auto& band : field.band) {
        band.cover.assign(total, 0.0f);
        band.base.assign(total, 0.0f);
        band.top.assign(total, 0.0f);
        band.opticalDepth.assign(total, 0.0f);
        band.iceShare.assign(total, 0.0f);
        band.windX.assign(total, 0.0f);
        band.windZ.assign(total, 0.0f);
        band.genus.assign(total, 0u);
    }
    field.heaping.assign(total, 0.0f);
    field.rain.assign(total, 0.0f);
    field.snow.assign(total, 0.0f);
    proj.snowpack.assign(total, 0.0f);
    field.snowLine.assign(total, 0.0f);
    field.snowLadder.assign(total * weather::SnowRungs, 0.0f);
    field.aerosolDepth.assign(total, 0.0f);
    field.hazeDepth.assign(total, 0.0f);
    field.hazeTop.assign(total, 0.0f);
    field.hazeColour.assign(total * weather::HazeColours, 0.0f);
    field.ashAloft.assign(total, 0.0f);
    field.ashLevel.assign(total, 0.0f);
    if (airState.volcanic.fallRevision != 0) {
        constexpr double ashCell = CellMetres / CloudProjection::AshGroundResolution;
        const double ashX = snapX - 0.5 * GridCells * ashCell;
        const double ashZ = snapZ - 0.5 * GridCells * ashCell;
        proj.ashGround.resize(total);
        for (int z = 0; z < GridCells; ++z) {
            for (int x = 0; x < GridCells; ++x) {
                const auto dir = geometry::normalized(geometry::localToEcef(
                    anchor, ashX + (x + 0.5) * ashCell, 0.0, ashZ + (z + 0.5) * ashCell));
                proj.ashGround[size_t(z) * GridCells + size_t(x)] = float(volcanism::volcanicAshFallAt(airState, dir));
            }
        }
        if (std::none_of(proj.ashGround.begin(), proj.ashGround.end(), [](float dose) { return dose > 0.0f; })) {
            proj.ashGround.clear();
        }
    }

    // Pass 1: Sample terrain height, climate anchor, and T42 global air across all 32x32 cells (parallel across rows when `pool` is provided).
    std::vector<CellSample> cells(total);
    const auto runPass1Rows = [&](int zBegin, int zEnd) {
        planet::QueryHint rowHint{};
        for (int z = zBegin; z < zEnd; ++z) {
            const double lz = proj.origin[1] + (double(z) + 0.5) * CellMetres;
            for (int x = 0; x < GridCells; ++x) {
                const double lx = proj.origin[0] + (double(x) + 0.5) * CellMetres;
                const size_t idx = size_t(z) * GridCells + size_t(x);
                const geometry::Vec3 ecef = geometry::localToEcef(anchor, lx, sea, lz);
                const geometry::Vec3 uDir = geometry::normalized(ecef);
                const terrain::TerrainColumn col = planet::samplePlanetTerrain(planet, uDir, &rowHint, CellMetres);
                const double localGround = std::max(terrain::waterSurface(col), col.ground);
                const weather::AirSample air = volcanism::sampleVolcanicSpectralAir(
                    airState, uDir, localGround - sea, events, calendarSeconds, flowState);
                const geometry::Vec3 wind = geometry::ecefVectorToLocal(anchor, air.wind);
                const planet::PlanetMacroClimate macro = planet::samplePlanetMacroClimate(planet, uDir, &rowHint);
                const double macroElev = macro.elevationM;
                const double climateT = macro.temperatureK - LapseRate * (localGround - macroElev);
                cells[idx] = {uDir, air, wind, localGround, macroElev, climateT};
            }
        }
    };
    if (pool && pool->threads() > 1) {
        pool->parallelFor(GridCells, runPass1Rows, 2);
    } else {
        runPass1Rows(0, GridCells);
    }

    // C-infinity continuous planetary wave drift (rigid rotation around S² polar axis at ~8.5 m/s synoptic speed)
    // eliminates the v(t)*t phase-jump bug where changing local wind velocity teleported the entire sky!
    const double driftAng = calendarSeconds * (8.5 / geometry::PlanetRadius);
    const double cosD = std::cos(driftAng), sinD = std::sin(driftAng);
    const double upperAng = driftAng * 1.65;
    const double cosU = std::cos(upperAng), sinU = std::sin(upperAng);
    const double cellLifecycle = calendarSeconds / 14400.0; // ~4 h smooth convective cell birth/decay evolution
    const uint64_t seed = pSum.seed;

    std::array<std::vector<AnvilSeed>, GridCells> rowAnvils;
    // Pass 2: Local orographic forcing (wind · ∇h), mesoscale fronts & convective cells, and separated WMO regimes.
    const auto runPass2Rows = [&](int zBegin, int zEnd) {
        for (int z = zBegin; z < zEnd; ++z) {
        auto& anvils = rowAnvils[size_t(z)];
        const int zm = std::max(0, z - 1);
        const int zp = std::min(GridCells - 1, z + 1);
        const double invDz = 1.0 / (double(zp - zm) * CellMetres);
        for (int x = 0; x < GridCells; ++x) {
            const int xm = std::max(0, x - 1);
            const int xp = std::min(GridCells - 1, x + 1);
            const double invDx = 1.0 / (double(xp - xm) * CellMetres);
            const size_t idx = size_t(z) * GridCells + size_t(x);
            const CellSample& cs = cells[idx];
            const weather::AirSample& air = cs.air;
            const geometry::Vec3& wind = cs.wind;

            // Local terrain slope along wind vector -> real windward ascent & leeward foehn clearing!
            const double dhDx = (cells[size_t(z) * GridCells + size_t(xp)].ground - cells[size_t(z) * GridCells + size_t(xm)].ground) * invDx;
            const double dhDz = (cells[size_t(zp) * GridCells + size_t(x)].ground - cells[size_t(zm) * GridCells + size_t(x)].ground) * invDz;
            const double wOro = std::clamp(wind.x * dhDx + wind.z * dhDz, -1.5, 1.5); // m/s vertical orographic velocity
            const double oroLift = std::clamp(wOro / 0.45, -1.0, 1.0);
            const double reliefAgl = std::max(0.0, cs.ground - sea);

            // Smoothly advected S² coordinates for mesoscale fronts (~130 km), convective cells (~36 km), and upper cirrus (~160 km).
            const geometry::Vec3 pAdv{
                cs.uDir.x * cosD + cs.uDir.y * sinD,
                -cs.uDir.x * sinD + cs.uDir.y * cosD,
                cs.uDir.z,
            };
            const geometry::Vec3 pUpper{
                cs.uDir.x * cosU + cs.uDir.y * sinU,
                -cs.uDir.x * sinU + cs.uDir.y * cosU,
                cs.uDir.z,
            };
            const double mesoFront =
                0.68 * core::gradientNoise3(seed ^ 0x4D45534FULL, pAdv.x * 46.0, pAdv.y * 46.0, pAdv.z * 46.0)
              + 0.32 * core::gradientNoise3(seed ^ 0x4D455350ULL, pAdv.x * 112.0, pAdv.y * 112.0, pAdv.z * 112.0);
            const double rawCell =
                0.65 * core::gradientNoise3(seed ^ 0x43454C4CULL, pAdv.x * 165.0 + cellLifecycle * 0.14, pAdv.y * 165.0 - cellLifecycle * 0.11, pAdv.z * 165.0 + cellLifecycle * 0.09)
              + 0.35 * core::gradientNoise3(seed ^ 0x43454C4DULL, pAdv.x * 310.0 - cellLifecycle * 0.16, pAdv.y * 310.0 + cellLifecycle * 0.14, pAdv.z * 310.0);
            const double mesoCell = smoothstep(0.10, 0.72, rawCell);
            const double upperWave =
                0.70 * core::gradientNoise3(seed ^ 0x43495252ULL, pUpper.x * 38.0, pUpper.y * 38.0, pUpper.z * 38.0)
              + 0.30 * core::gradientNoise3(seed ^ 0x43495253ULL, pUpper.x * 92.0, pUpper.y * 92.0, pUpper.z * 92.0);

            const double tempC = air.temperature - 273.15;
            const double rhBase = std::clamp(air.humidity, 0.0, 1.0);
            const double coverBase = std::clamp(air.cloudCover, 0.0, 1.0);
            // Synoptic pressure anomaly uses MSL sea-level pressure, not elevation-reduced station pressure (DREV-020).
            const double presHpa = air.seaLevelPressure * 0.01;
            const double lowPress = std::clamp((1015.0 - presHpa) / 22.0, 0.0, 1.0);
            const double highPress = std::clamp((presHpa - 1015.0) / 18.0, 0.0, 1.0);
            const double windSpd = std::hypot(wind.x, wind.z);
            const double basePrecipMmH = std::max(0.0, air.precipitation * 3.6e6);

            // Mesoscale + orographic effective humidity & cloud envelope:
            // High-pressure domes & leeward foehn slopes open into crisp clear blue sky; fronts & windward ridges build clouds.
            const double rhEff = std::clamp(rhBase + 0.16 * mesoFront + 0.22 * oroLift - 0.12 * highPress, 0.0, 1.0);
            const double synEnv = std::clamp(coverBase + 0.38 * mesoFront + 0.30 * oroLift - 0.22 * highPress, 0.0, 1.0);

            // Convective instability (CAPE proxy): warm humid boundary layer + cyclonic/orographic lift.
            const double warmInstab = std::clamp((tempC - 4.0) / 18.0, 0.0, 1.0);
            const double moistInstab = smoothstep(0.45, 0.78, rhEff);
            const double cape = warmInstab * moistInstab * std::clamp(0.44 + 0.62 * lowPress + 0.55 * std::max(0.0, oroLift) + 0.34 * std::max(0.0, mesoFront), 0.0, 1.35);
            const double cellTrigger = cape * mesoCell;

            // Smooth continuous storm strength (0..1) eliminates blocky binary height jumps & diagonal wedge ramps!
            double stormRaw = hasOcean ? std::max(cellTrigger, (basePrecipMmH > 0.35 && cape > 0.30) ? mesoCell * 0.82 : 0.0) : 0.0;
            // Live Supercells & Hurricane eyewalls ALWAYS forge real brooding Cumulonimbus thunderheads overhead
            // (preserving the clear eye inside r < 0.34 * Rmax of hurricanes) so tornados never sit under empty stars!
            double vortexCloudBoost = 0.0;
            if (hasOcean) {
                for (const auto& sc : airState.storms) {
                    if (sc.intensity < 0.22) continue;
                    const double ang = std::acos(std::clamp(geometry::dot(cs.uDir, sc.center), -1.0, 1.0));
                    const double dist = ang * geometry::PlanetRadius;
                    const double outer = std::max(sc.radiusOuter, 1.0);
                    if (dist >= outer * 1.05) continue;
                    if (sc.kind == weather::StormKind::Supercell) {
                        const double core = (1.0 - smoothstep(outer * 0.18, outer * 1.05, dist)) * sc.intensity;
                        vortexCloudBoost = std::max(vortexCloudBoost, core * 1.15);
                    } else if (sc.kind == weather::StormKind::Hurricane) {
                        const double eyeClear = smoothstep(sc.radiusMax * 0.28, sc.radiusMax * 0.65, dist);
                        const double wall = (1.0 - smoothstep(sc.radiusMax * 0.85, outer * 1.05, dist)) * eyeClear * sc.intensity;
                        vortexCloudBoost = std::max(vortexCloudBoost, wall * 1.10);
                    }
                }
            }
            stormRaw = std::max(stormRaw, vortexCloudBoost);
            const double stormStrength = smoothstep(0.24, 0.58, stormRaw);
            const bool stormCb = stormStrength > 0.38;

            // Continuous regime weights eliminate sudden cloud-type / thickness / cover snaps during timelapse!
            const double frontPrecip = smoothstep(0.08, 0.38, basePrecipMmH) * smoothstep(0.46, 0.66, synEnv);
            const double frontMoist = smoothstep(0.62, 0.80, synEnv) * smoothstep(0.60, 0.78, rhEff)
                                    * smoothstep(0.20, 0.48, std::max(lowPress, oroLift));
            const double frontUnion = frontPrecip + frontMoist - frontPrecip * frontMoist;
            const double frontWeight = hasOcean ? frontUnion * (1.0 - stormStrength) : 0.0;
            const bool frontRain = frontWeight > 0.5;
            // Sample the authoritative flux at this world position. Projection extent and
            // cloud styling cannot change the rain and snow falling on a cell.
            const double precip = basePrecipMmH / 3600.0; // kg/m²/s
            field.rain[idx] = float(precip * (1.0 - air.snowShare));
            field.snow[idx] = float(precip * air.snowShare);

            const double heaping = std::clamp(
                warmInstab * (0.45 + 0.40 * mesoCell + 0.25 * std::max(0.0, oroLift)) * (1.0 - 0.55 * frontWeight)
                + 0.55 * stormStrength,
                0.0, 1.0);

            // Band 0 (Low clouds): LCL sits cleanly above local terrain; supercells pull the storm base lower & darker!
            const double lclAgl = std::clamp(
                950.0 + (1.0 - rhEff) * 1650.0 - std::max(0.0, oroLift) * 280.0 - vortexCloudBoost * 950.0,
                720.0, 2700.0);
            double lowCover = 0.0;
            if (hasOcean) {
                const double broken = smoothstep(0.18, 0.78, synEnv) * (0.35 + 0.65 * smoothstep(0.32, 0.72, rhEff));
                const double puff = broken * (0.55 + 0.65 * mesoCell);
                const double frontCov = std::clamp(0.68 + 0.28 * synEnv, 0.0, 0.96);
                const double baseCov = puff * (1.0 - frontWeight) + frontCov * frontWeight;
                lowCover = std::clamp(std::max(baseCov, 0.94 * stormStrength), 0.0, 0.97);
            }
            const double lowBase = cs.ground + lclAgl;
            const double fairThick = 750.0 + 1350.0 * heaping;
            const double frontThick = 1500.0 + 850.0 * lowPress;
            const double lowThick = fairThick * (1.0 - frontWeight) + frontThick * frontWeight + 1650.0 * stormStrength;
            const double lowTop = lowBase + lowThick;
            const double lowMidTempC = tempC - LapseRate * (lclAgl + 0.5 * lowThick);
            const double lowIce = std::clamp((-2.0 - lowMidTempC) / 18.0, 0.0, 1.0);
            const double fairDepth = 4.2 + 7.2 * heaping + 4.8 * lowPress;
            const double frontDepth = 13.0 + 11.0 * lowPress;
            const double lowDepth = lowCover * (fairDepth * (1.0 - frontWeight) + frontDepth * frontWeight + 24.0 * stormStrength);
            const weather::Genus lowGenus =
                stormCb ? weather::Genus::Cumulonimbus
                : frontRain ? weather::Genus::Nimbostratus
                : (lowCover > 0.72 && heaping < 0.25) ? weather::Genus::Stratus
                : (lowCover > 0.44 && heaping < 0.52) ? weather::Genus::Stratocumulus
                                                       : weather::Genus::Cumulus;

            field.band[0].cover[idx] = float(lowCover);
            field.band[0].base[idx] = float(lowBase);
            field.band[0].top[idx] = float(lowTop);
            field.band[0].opticalDepth[idx] = float(lowDepth);
            field.band[0].iceShare[idx] = float(lowIce);
            field.band[0].windX[idx] = float(wind.x);
            field.band[0].windZ[idx] = float(wind.z);
            field.band[0].genus[idx] = uint8_t(lowGenus);

            // Band 1 (Mid-level): smooth altitude & cover envelope blended by continuous regime weights (zero binary snaps!).
            const double leeWeight = hasOcean
                ? smoothstep(800.0, 1250.0, reliefAgl) * smoothstep(0.10, 0.28, std::abs(oroLift))
                  * smoothstep(0.30, 0.48, rhBase) * (1.0 - stormStrength) * (1.0 - frontWeight)
                : 0.0;
            const bool leeWave = leeWeight > 0.5;
            double midCover = 0.0;
            if (hasOcean) {
                const double frontEdge = smoothstep(0.08, 0.65, mesoFront + 0.25 * lowPress - 0.35 * highPress);
                const double baseMid = std::clamp(frontEdge * smoothstep(0.46, 0.78, rhBase) * (0.45 + 0.45 * lowPress), 0.0, 0.76);
                const double leeMid = std::clamp(0.28 + 0.42 * std::abs(oroLift) * smoothstep(-0.2, 0.6, mesoFront), 0.0, 0.72);
                const double frontMid = std::clamp(0.55 + 0.35 * lowPress, 0.0, 0.90);
                const double blendedMid = (baseMid * (1.0 - leeWeight) + leeMid * leeWeight) * (1.0 - frontWeight)
                                        + frontMid * frontWeight;
                midCover = std::clamp(std::max(blendedMid, 0.84 * stormStrength), 0.0, 0.92);
            }
            const double normalMidBase = std::max(lowTop + 450.0, sea + 3900.0 + (1.0 - lowPress) * 450.0);
            const double stormMidBase = lowTop - 450.0;
            const double midBase = normalMidBase * (1.0 - stormStrength) + stormMidBase * stormStrength;
            const double midThick = (950.0 + 750.0 * lowPress) + 2450.0 * stormStrength;
            const double midTop = midBase + midThick;
            const double midTempC = tempC - LapseRate * (0.5 * (midBase + midTop) - cs.ground);
            const double midIce = std::clamp((-4.0 - midTempC) / 16.0, 0.0, 1.0);
            const core::Vec2 midWind = rotate2D(wind.x * 1.38, wind.z * 1.38, 0.22);
            const weather::Genus midGenus =
                stormCb ? weather::Genus::Cumulonimbus
                : leeWave ? weather::Genus::Altocumulus
                : (midCover > 0.56 || lowPress > 0.48) ? weather::Genus::Altostratus
                                                       : weather::Genus::Altocumulus;

            field.band[1].cover[idx] = float(midCover);
            field.band[1].base[idx] = float(midBase);
            field.band[1].top[idx] = float(midTop);
            field.band[1].opticalDepth[idx] = float(midCover * ((2.2 + 6.2 * lowPress) + 18.0 * stormStrength));
            field.band[1].iceShare[idx] = float(midIce);
            field.band[1].windX[idx] = float(midWind.x);
            field.band[1].windZ[idx] = float(midWind.z);
            field.band[1].genus[idx] = uint8_t(midGenus);

            // Band 2 (High tropospheric Cirrus / Cirrostratus / Cumulonimbus feathered ice anvil):
            const core::Vec2 highWind = rotate2D(wind.x * 1.85, wind.z * 1.85, 0.36);
            double highCover = 0.0;
            if (hasOcean) {
                const double jetCirrus = smoothstep(-0.08, 0.68, upperWave + 0.28 * lowPress - 0.18 * highPress);
                highCover = std::clamp(jetCirrus * (0.18 + 0.48 * rhBase + 0.25 * lowPress), 0.0, 0.72);
                if (highCover < 0.09) highCover = 0.0;
                highCover = std::clamp(std::max(highCover, 0.86 * stormStrength), 0.0, 0.94);
            }
            const double normalHighBase = std::max(midTop + 950.0, sea + 8700.0 + warmInstab * 800.0);
            const double stormHighBase = midTop - 550.0;
            const double highBase = normalHighBase * (1.0 - stormStrength) + stormHighBase * stormStrength;
            const double highTop = highBase + 1150.0 + 700.0 * lowPress + 1100.0 * stormStrength;
            const weather::Genus highGenus =
                stormCb ? weather::Genus::Cumulonimbus
                : (highCover > 0.56 && lowPress > 0.42) ? weather::Genus::Cirrostratus
                : (heaping > 0.50 && highCover > 0.26) ? weather::Genus::Cirrocumulus
                                                       : weather::Genus::Cirrus;

            field.band[2].cover[idx] = float(highCover);
            field.band[2].base[idx] = float(highBase);
            field.band[2].top[idx] = float(highTop);
            field.band[2].opticalDepth[idx] = float(highCover * ((0.26 + 0.95 * lowPress) + 10.5 * stormStrength));
            field.band[2].iceShare[idx] = 1.0f;
            field.band[2].windX[idx] = float(highWind.x);
            field.band[2].windZ[idx] = float(highWind.z);
            field.band[2].genus[idx] = uint8_t(highGenus);

            if (stormStrength > 0.06) {
                const double hSpd = std::hypot(highWind.x, highWind.z);
                const double dx = hSpd > 0.5 ? highWind.x / hSpd : 1.0;
                const double dz = hSpd > 0.5 ? highWind.z / hSpd : 0.0;
                anvils.push_back({x, z, highBase, highTop, dx, dz, stormStrength});
            }

            field.heaping[idx] = float(heaping);

            // Freezing level & elevation snow ladder anchored to SpherePlanet mean climate + authoritative snowpack (DREV-014).
            const double weatherDelta = std::clamp(air.temperature - cs.climateT, -3.5, 3.5);
            const double effTempC = (cs.climateT + weatherDelta) - 273.15;
            const double snowLine = std::max(0.0, reliefAgl + (effTempC + 1.0) / LapseRate);
            field.snowLine[idx] = float(snowLine);
            const double authPack = std::clamp(air.snowpack, 0.0, 160.0);
            proj.snowpack[idx] = float(authPack);
            for (int r = 0; r < weather::SnowRungs; ++r) {
                const double rung = weather::SnowLadder[size_t(r)];
                const double above = std::max(0.0, rung - snowLine);
                // Smooth 300 m transition prevents 400 m elevation bands from flashing when snowLine crosses a rung.
                const double packHere = smoothstep(snowLine - 150.0, snowLine + 150.0, rung) * authPack;
                field.snowLadder[idx * weather::SnowRungs + size_t(r)] = float(std::clamp(above * 0.08 + packHere, 0.0, 160.0));
            }

            // Boundary-layer atmospheric haze from humidity + S2 dust/sea-salt load.
            const double dustDepth = std::clamp(air.dust * 3.5e6, 0.0, 0.65);
            const double moistHaze = 0.028 + 0.085 * rhEff * rhEff + 0.002 * std::min(windSpd, 25.0);
            field.aerosolDepth[idx] = float(dustDepth * 0.35);
            field.hazeDepth[idx] = float(moistHaze + dustDepth);
            field.hazeTop[idx] = float(2200.0);
            float* hc = &field.hazeColour[idx * weather::HazeColours];
            hc[0] = float(0.84 + 0.14 * dustDepth);
            hc[1] = float(1.18 - 0.14 * dustDepth);
            hc[2] = 0.94f;
            hc[3] = 0.93f;
            hc[4] = 0.91f;
            field.ashAloft[idx] = 0.0f;
            field.ashLevel[idx] = 0.0f;
        }
        }
    };
    if (pool && pool->threads() > 1) {
        pool->parallelFor(GridCells, runPass2Rows, 2);
    } else {
        runPass2Rows(0, GridCells);
    }

    // Pass 3: Project wind-sheared Cumulonimbus ice anvils (incus) 1..4 cells (12..48 km) downwind along upper wind!
    for (const auto& anvils : rowAnvils)
    for (const AnvilSeed& a : anvils) {
        const double perpX = -a.dirZ;
        const double perpZ = a.dirX;
        for (int step = 1; step <= 4; ++step) {
            const double falloff = std::pow(1.0 - double(step) / 4.8, 1.15) * a.strength;
            const int spread = (step >= 2) ? 1 : 0;
            for (int side = -spread; side <= spread; ++side) {
                const int tx = int(std::lround(double(a.x) + a.dirX * double(step) + perpX * double(side) * 0.85));
                const int tz = int(std::lround(double(a.z) + a.dirZ * double(step) + perpZ * double(side) * 0.85));
                if (tx < 0 || tx >= GridCells || tz < 0 || tz >= GridCells) continue;
                const size_t tidx = size_t(tz) * GridCells + size_t(tx);
                const double sideGain = side == 0 ? 1.0 : 0.58;
                const double anvilCov = std::clamp(0.82 * falloff * sideGain, 0.0, 0.90);
                if (anvilCov <= double(field.band[2].cover[tidx])) continue;
                field.band[2].cover[tidx] = float(anvilCov);
                // Smoothly blend altitude toward the destination's existing Band 2 height (prevents sloped ramp wedges!).
                const double wBlend = std::clamp(falloff * sideGain, 0.0, 1.0);
                const double dstBase = double(field.band[2].base[tidx]);
                const double dstTop = double(field.band[2].top[tidx]);
                const double targetBase = a.base + 320.0 * double(step);
                const double targetTop = a.top + 80.0 * double(step);
                field.band[2].base[tidx] = float(dstBase * (1.0 - wBlend) + targetBase * wBlend);
                field.band[2].top[tidx] = float(dstTop * (1.0 - wBlend) + targetTop * wBlend);
                field.band[2].opticalDepth[tidx] = float(anvilCov * (4.2 + 4.8 * falloff));
                field.band[2].iceShare[tidx] = 1.0f;
                field.band[2].genus[tidx] = uint8_t(weather::Genus::Cumulonimbus);
            }
        }
    }

    return proj;
}

CloudProjection projectSphereClouds(
    const planet::World& sphere,
    const geometry::TangentAnchor& anchor,
    double centerX,
    double centerZ,
    double calendarSeconds,
    core::Workers* pool) {
    return projectSphereClouds(sphere.planet, sphere.air, anchor, centerX, centerZ, calendarSeconds, pool,
                               sphere.activeEvents, &sphere.volcanicFlows);
}

} // namespace derivean
