#include "weather/fn/SpectralAirInternal.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "geometry/constant/Sphere.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/StormSystems.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::weather {

void stepSpectralAirMoisture(SpectralAir& air, const SpectralAirContext& ctx, AirStepWorkspace& aws, double dt) {
    const spectral::SpectralBasis& b = air.basis;
    const int nLat = b.nLat, nLon = b.nLon;
    const size_t total = size_t(nLat) * size_t(nLon);
    const double areaScale = (2.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius) / double(nLon);
    const bool hasLonTrig = b.cosLon.size() == size_t(nLon) && b.sinLon.size() == size_t(nLon);

    const auto& nextTemp = aws.nextTemp;
    auto& nextMoist = aws.nextMoist;
    auto& nextCloud = aws.nextCloud;
    auto& nextDust = aws.nextDust;
    const auto& advMoist = aws.advMoist;
    const auto& vertMotionGrid = aws.vertMotionGrid;

    // Exchange water between each column and the reservoirs under it.
    double deltaOceanKg = 0.0, lakeMassKg = 0.0;
    double vapourMassKg = 0.0, snowMassKg = 0.0, surfaceMassKg = 0.0, soilMassKg = 0.0;
    constexpr double SoilCapKgM2 = 180.0;
    const double condenseFrac = -core::approx::expm1(-dt / 9000.0);
    const double runoffFrac = -core::approx::expm1(-dt / (3.0 * 86400.0));
    const double baseflowFrac = -core::approx::expm1(-dt / (14.0 * 86400.0));
    const double cloudGrowFrac = -core::approx::expm1(-dt / (9.0 * 3600.0));
    const double cloudDecayFrac = -core::approx::expm1(-dt / (13.0 * 3600.0));
    const double dustDryDecay = core::approx::exp(-dt / (4.0 * 86400.0));
    const bool hasOceanReturn = ctx.ocean.surfaceWater > ctx.hydrology.freshwaterVolume && air.waterLedger.oceanMassKg > 0.0;
    for (int j = 0; j < nLat; ++j) {
        const double cellArea = b.weight[size_t(j)] * areaScale;
        const double sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
        for (int i = 0; i < nLon; ++i) {
            const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
            const double cLon = hasLonTrig ? b.cosLon[size_t(i)] : core::approx::cos(2.0 * std::numbers::pi * double(i) / double(nLon));
            const double sLon = hasLonTrig ? b.sinLon[size_t(i)] : core::approx::sin(2.0 * std::numbers::pi * double(i) / double(nLon));
            const geometry::Vec3 uDir{cosL * cLon, cosL * sLon, sinL};
            const double tNow = nextTemp[idx];
            const double cap = vapourCapacity(tNow);
            const double ew = air.eastWind[idx], nw = air.northWind[idx];
            const double speed = std::sqrt(ew * ew + nw * nw);
            const double evapSpd = std::min(speed, 16.0);
            const double vertMotion = vertMotionGrid[idx];
            const double oceanShare = std::clamp(1.0 - air.landMask[idx], 0.0, 1.0);
            const double lakeShare = air.lakeCover[idx];
            const double landShare = air.landMask[idx] - lakeShare;

            double m = advMoist[idx];
            double snow = air.snowpack[idx];
            double soil = air.soilMoisture[idx];
            double surf = air.surfaceWater[idx];

            double& lake = air.lakeWaterKg[idx];
            const double magmaHere = air.magma.size() == total ? std::clamp(air.magma[idx], 0.0, 1.0) : 0.0;
            const double waterDemand = 0.90e-6 * (4.8 + 0.35 * evapSpd) * std::max(0.0, 0.87 * cap - m) * dt;
            // Lava-pool ocean/lake boiling steam plume: hydrothermal vaporization at active lava-water
            // contacts draws strictly from local liquid stock (conserving WaterCycleLedger exactly).
            const double lavaSteamDemand = magmaHere > 0.01 ? magmaHere * 1.2e-4 * dt : 0.0; // up to ~0.43 mm/h regional steam plume
            if (ctx.ocean.surfaceWater > 0.0 && oceanShare > 0.0) {
                const double iceLid = (air.seaIce.size() == total) ? (1.0 - 0.90 * std::clamp(air.seaIce[idx], 0.0, 1.0)) : 1.0;
                const double oceanEvap = std::min((waterDemand * iceLid + lavaSteamDemand) * oceanShare * cellArea,
                                                  std::max(0.0, air.waterLedger.oceanMassKg + deltaOceanKg));
                m += oceanEvap / cellArea;
                deltaOceanKg -= oceanEvap;
            }
            const double lakeEvap = std::min(lake, (waterDemand + lavaSteamDemand) * lakeShare * cellArea);
            m += lakeEvap / cellArea;
            lake -= lakeEvap;
            if (landShare > 0.0) {
                // Land evapotranspiration up to 100% RH (no artificial 54% RH ceiling), bounded by available moisture.
                const double potLand = landShare * 1.4e-7 * (3.0 + 0.35 * evapSpd) * std::max(0.0, cap - m) * dt;
                const double fromSurf = std::min(surf, potLand);
                surf -= fromSurf;
                m += fromSurf;
                const double fromSoil = std::min(soil, potLand - fromSurf);
                soil -= fromSoil;
                m += fromSoil;
            }

            // Conservative condensation (synoptic + storm core) drawn strictly from available column vapour `m`.
            const double onsetFrac = std::clamp(0.84 - 0.16 * std::max(0.0, vertMotion), 0.66, 0.88);
            const double onset = onsetFrac * cap;
            double condensed = 0.0;
            if (m > onset) {
                condensed = (m - onset) * condenseFrac;
            }
            if (!air.storms.empty() && m > condensed) {
                const StormContribution st = sampleStormSystems(air, uDir);
                if (st.precipMmH > 0.0) {
                    const double stormNeed = (st.precipMmH / 3600.0) * dt; // 1 mm/h == 1/3600 kg/m²/s
                    condensed += std::min(m - condensed, stormNeed);
                }
            }
            condensed = std::clamp(condensed, 0.0, m);
            m -= condensed;
            const double rain = dt > 0.0 ? condensed / (1000.0 * dt) : 0.0; // kg/m² -> m/s water depth
            air.precipitation[idx] = rain;

            // Each surface receives its share. Lakes use liquid equivalent for rain and snow.
            deltaOceanKg += condensed * oceanShare * cellArea;
            lake += condensed * lakeShare * cellArea;
            const double landPrecip = condensed * landShare;
            if (landPrecip > 0.0) {
                const double snowShare = std::clamp((275.15 - tNow) / 4.0, 0.0, 1.0);
                const double toSnow = landPrecip * snowShare;
                const double toLiquid = landPrecip - toSnow;
                snow += toSnow;
                const double soilRoom = std::max(0.0, SoilCapKgM2 * landShare - soil);
                const double infil = std::min(toLiquid * 0.65, soilRoom);
                soil += infil;
                surf += (toLiquid - infil);
            }

            // Degree-day snowmelt (Martinec 1975, ~3.5 mm/°C/day) transfers snowpack -> soil & surface runoff.
            if (snow > 0.0 && tNow > 273.15 && landShare > 0.0) {
                const double melt = std::min(snow, (tNow - 273.15) * (3.5 / 86400.0) * dt * landShare);
                snow -= melt;
                const double soilRoom = std::max(0.0, SoilCapKgM2 * landShare - soil);
                const double infil = std::min(melt * 0.55, soilRoom);
                soil += infil;
                surf += (melt - infil);
            }

            // River runoff & groundwater baseflow return excess land water to the ocean ONLY when
            // a marine ocean actually exists; on dry or endorheic ocean-free planets, retain runoff
            // locally on land instead of teleporting water into oceanMassKg.
            if (hasOceanReturn) {
                if (surf > 0.0) {
                    const double runoff = surf * runoffFrac;
                    surf -= runoff;
                    deltaOceanKg += runoff * cellArea;
                }
                if (soil > 40.0 * landShare) {
                    const double baseflow = (soil - 40.0 * landShare) * baseflowFrac;
                    soil -= baseflow;
                    deltaOceanKg += baseflow * cellArea;
                }
            }

            nextMoist[idx] = m;
            lakeMassKg += lake;
            air.snowpack[idx] = snow;
            air.soilMoisture[idx] = soil;
            air.surfaceWater[idx] = surf;
            vapourMassKg += m * cellArea;
            snowMassKg += snow * cellArea;
            surfaceMassKg += surf * cellArea;
            soilMassKg += soil * cellArea;

            const double rh = std::clamp(m / std::max(0.1, cap), 0.0, 1.0);
            const double rhCrit = std::clamp(0.55 - 0.28 * vertMotion, 0.32, 0.86);
            const double rhFull = std::max(rhCrit + 0.12, onsetFrac + 0.02);
            const double rawCov = std::clamp((rh - rhCrit) / (rhFull - rhCrit), 0.0, 1.0);
            const double rainBoost = std::clamp(rain * 3.6e6 * 0.22, 0.0, 0.50);
            const double steamPlumeBoost = (magmaHere > 0.01 && (oceanShare > 0.0 || lakeShare > 0.0))
                ? std::clamp(0.45 * magmaHere, 0.0, 0.45) : 0.0;
            const double cEq = std::clamp(core::approx::pow(rawCov, 1.08) + rainBoost + steamPlumeBoost, 0.0, 1.0);
            const double cAdv = nextCloud[idx];
            // Convective boiling steam plumes spin up cumulus cloud cover on ~30-minute convective
            // timescales rather than the 9-hour stratiform condensation timescale.
            double cFrac;
            if (cEq > cAdv) {
                if (steamPlumeBoost > 0.0) {
                    const double growTau = std::fma(std::clamp(magmaHere, 0.0, 1.0), 1800.0 - 9.0 * 3600.0, 9.0 * 3600.0);
                    cFrac = -core::approx::expm1(-dt / growTau);
                } else {
                    cFrac = cloudGrowFrac;
                }
            } else {
                cFrac = cloudDecayFrac;
            }
            nextCloud[idx] = std::clamp(cAdv + (cEq - cAdv) * cFrac, 0.0, 1.0);

            // Dust / sea-salt aerosol source & washout.
            double d = nextDust[idx];
            const double arid = landShare * std::max(0.0, 1.0 - rh * 1.4);
            if (arid > 0.1 && speed > 6.0) d += 1.5e-12 * arid * (speed - 6.0) * (speed - 6.0) * dt;
            d *= (rain > 0.0) ? (dustDryDecay * core::approx::exp(-dt * 600.0 * rain)) : dustDryDecay;
            nextDust[idx] = std::max(1e-9, d);
        }
    }
    air.waterLedger.oceanMassKg += deltaOceanKg;
    air.waterLedger.lakeMassKg = lakeMassKg;
    air.waterLedger.vapourMassKg = vapourMassKg;
    air.waterLedger.snowpackMassKg = snowMassKg;
    air.waterLedger.surfaceMassKg = surfaceMassKg;
    air.waterLedger.soilMassKg = soilMassKg;
}

} // namespace derivean::weather
