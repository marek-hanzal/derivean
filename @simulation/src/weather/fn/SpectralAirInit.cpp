#include "weather/fn/SpectralAir.hpp"

#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/Noise.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "physics/constant/Water.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "spectral/fn/SpectralBasis.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "hydrology/type/RiverWater.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/StormSystems.hpp"
#include "weather/fn/WeatherWater.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>

namespace derivean::weather {

SpectralAir makeSpectralAir(const planet::Planet& planet, int truncation) {
    SpectralAir air;
    air.basis = *spectral::sharedSpectralBasis(truncation);
    air.rotation = 2.0 * std::numbers::pi / astronomy::deepTimeAt(planet.time).siderealDay;
    air.volcanic.datumM = weatherDatum(planet);

    const spectral::SpectralBasis& b = air.basis;
    const size_t total = size_t(b.nLat) * size_t(b.nLon);
    air.orography.assign(total, 0.0);
    air.landMask.assign(total, 0.0);
    air.magma.assign(total, 0.0);
    air.seaSurfaceTemp.assign(total, 288.0);
    air.vorticity.assign(total, 0.0);
    air.stream.assign(total, 0.0);
    air.eastWind.assign(total, 0.0);
    air.northWind.assign(total, 0.0);
    air.temperature.assign(total, 288.0);
    air.moisture.assign(total, 15.0);
    air.snowpack.assign(total, 0.0);
    air.soilMoisture.assign(total, 0.0);
    air.surfaceWater.assign(total, 0.0);
    air.referencePressurePa = planet.state.surfacePressurePa;
    air.gas = radiation::airColumnGas({planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5});
    air.tropopauseKelvin = planet::planetTropopauseKelvin(planet);
    air.pressure.assign(total, air.referencePressurePa);
    air.precipitation.assign(total, 0.0);
    air.cloudCover.assign(total, 0.3);
    air.dust.assign(total, 1e-8);

    projectWeatherSurface(air, planet);
    WeatherLakes lakes = projectWeatherLakes(air, planet);
    for (size_t i = 0; i < total; ++i) air.landMask[i] = std::max(air.landMask[i], lakes.cover[i]);
    const bool hasClimateTemp = planet.grid && planet.climate.temperature.size() == size_t(planet.grid->cells);
    int32_t climateHint = -1;
    for (int j = 0; j < b.nLat; ++j) {
        const double sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
        for (int i = 0; i < b.nLon; ++i) {
            const double lon = 2.0 * std::numbers::pi * double(i) / double(b.nLon);
            const geometry::Vec3 dir{cosL * core::exact::cos(lon), cosL * core::exact::sin(lon), sinL};
            const size_t idx = size_t(j) * size_t(b.nLon) + size_t(i);
            const double above = air.orography[idx];
            const double land = air.landMask[idx] - lakes.cover[idx];
            double defaultT = 0.0;
            if (hasClimateTemp) {
                climateHint = grid::locateCell(*planet.grid, dir, climateHint);
                defaultT = double(planet.climate.temperature[size_t(climateHint)]);
            } else {
                const double span = std::fma(std::clamp((planet.climate.surfaceKelvin - 288.0) / 80.0, 0.0, 1.0), -12.0, 32.0);
                defaultT = planet.climate.surfaceKelvin + span * (cosL * cosL - 2.0 / 3.0) - WeatherLapseRate * above;
            }
            const double oceanW = (planet.ocean.surfaceWater > 0.0 && air.seaSurfaceTemp.size() == total)
                ? std::clamp(1.0 - air.landMask[idx], 0.0, 1.0)
                : 0.0;
            const double t = oceanW > 0.0
                ? std::fma(oceanW, air.seaSurfaceTemp[idx] - defaultT, defaultT)
                : defaultT;
            air.temperature[idx] = t;

            // Break zonal symmetry with organic 3D spherical Rossby cyclones/anticyclones at baroclinic scale (l ~ 6..12).
            const uint64_t seed = planet.seed;
            const double eddyA = core::gradientNoise3(seed ^ 0x524F5353ULL, dir.x * 5.2, dir.y * 5.2, dir.z * 5.2);
            const double eddyB = core::gradientNoise3(seed ^ 0x524F5354ULL, dir.x * 9.5, dir.y * 9.5, dir.z * 9.5);
            const double eddyC = core::gradientNoise3(seed ^ 0x524F5355ULL, dir.x * 15.0, dir.y * 15.0, dir.z * 15.0);
            const double eddyMix = 0.55 * eddyA + 0.30 * eddyB + 0.15 * eddyC;

            // Patchy 3D convective clusters & oceanic subtropical gyres (NEVER uniform horizontal latitude bands!).
            const double latShift = 0.24 * eddyA;
            const double gyrePatch = std::clamp(0.5 - 1.1 * eddyB, 0.0, 1.0);
            const double subtropDry = core::exact::exp(-core::exact::pow((std::abs(sinL + latShift) - 0.44) / 0.22, 2.0)) * gyrePatch * (0.45 + 0.55 * (1.0 - 0.5 * air.landMask[idx]));
            const double mjoPatch = core::exact::pow(std::clamp(eddyB + 0.45, 0.0, 1.0), 1.8);
            const double itczMoist = core::exact::exp(-core::exact::pow((sinL + latShift) / 0.22, 2.0)) * mjoPatch;
            const double baseRh = (land > 0.5 ? 0.44 : 0.62) - 0.14 * subtropDry + 0.12 * itczMoist + 0.26 * eddyMix;
            air.moisture[idx] = std::clamp(baseRh, 0.16, 0.88) * vapourCapacity(t);
            if (planet.ocean.surfaceWater > 0.0 && land > 0.0) {
                air.snowpack[idx] = t < 273.15 ? land * std::clamp((273.15 - t) * 4.0, 0.0, 80.0) : 0.0;
                air.soilMoisture[idx] = land * std::clamp(baseRh * 90.0, 8.0, 120.0);
            }
            air.cloudCover[idx] = std::clamp(0.32 + 0.48 * eddyMix + 0.22 * itczMoist - 0.20 * subtropDry, 0.0, 1.0);

            // Seed lively mid-latitude westerly jets + closed-core Rossby cyclones & anticyclones (peak ~18-26 m/s).
            // Smooth Coriolis sign `tanh(sinL / 0.18)` vanishes cleanly at the equator (zero ±1 equatorial seam!).
            const double coriolisSign = core::exact::tanh(sinL / 0.18);
            const double midLat = core::exact::exp(-core::exact::pow((std::abs(sinL) - 0.62) / 0.24, 2.0));
            const double eddyEnvelope = 0.28 + 0.72 * core::exact::exp(-core::exact::pow((std::abs(sinL) - 0.55) / 0.34, 2.0));
            air.vorticity[idx] = coriolisSign * 2.8e-5 * ((std::abs(sinL) - 0.62) / 0.22) * midLat
                               + 2.8e-5 * eddyMix * eddyEnvelope;
        }
    }

    spectral::SpectralWorkspace ws;
    spectral::toSpectral(b, air.vorticity, air.zetaRe, air.zetaIm, &ws);
    std::vector<double> psiRe(static_cast<size_t>(b.modes)), psiIm(static_cast<size_t>(b.modes));
    for (int k = 0; k < b.modes; ++k) {
        psiRe[size_t(k)] = air.zetaRe[size_t(k)] * b.lapInv[size_t(k)];
        psiIm[size_t(k)] = air.zetaIm[size_t(k)] * b.lapInv[size_t(k)];
    }
    spectral::toGrid(b, psiRe, psiIm, air.stream, &ws);
    spectral::windFromStream(b, psiRe, psiIm, air.eastWind, air.northWind, &ws);

    // Initialize closed global hydrologic mass ledger across ocean, vapour, snowpack, surface water & soil (DREV-014).
    const double areaScale = (2.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius) / double(b.nLon);
    WaterCycleLedger ledger{};
    air.condensedReferenceKg = std::max(0.0, planet.ocean.surfaceWater) * physics::LiquidEquivalentDensity;
    for (int j = 0; j < b.nLat; ++j) {
        const double cellArea = b.weight[size_t(j)] * areaScale;
        for (int i = 0; i < b.nLon; ++i) {
            const size_t idx = size_t(j) * size_t(b.nLon) + size_t(i);
            ledger.vapourMassKg += air.moisture[idx] * cellArea;
            ledger.snowpackMassKg += air.snowpack[idx] * cellArea;
            ledger.surfaceMassKg += air.surfaceWater[idx] * cellArea;
            ledger.soilMassKg += air.soilMoisture[idx] * cellArea;
        }
    }
    const double uncondensed = planet::vaporWaterVolume(planet) * physics::LiquidEquivalentDensity;
    const double running = planet.riverWater ? planet.riverWater->volumeM3 * physics::LiquidEquivalentDensity : 0.0;
    const double exchangeableLiquid = std::max(0.0, air.condensedReferenceKg - running);
    const double available = exchangeableLiquid + uncondensed;
    const double seeded = ledger.totalMassKg();
    if (seeded > available) {
        const double share = available / seeded;
        for (auto* field : {&air.moisture, &air.snowpack, &air.surfaceWater, &air.soilMoisture})
            for (double& amount : *field) amount *= share;
        ledger.vapourMassKg *= share;
        ledger.snowpackMassKg *= share;
        ledger.surfaceMassKg *= share;
        ledger.soilMassKg *= share;
    }
    const double active = ledger.totalMassKg();
    ledger.interiorMassKg = (planet::rockWaterVolume(planet) + planet.ledger.iceSheetWater) * physics::LiquidEquivalentDensity;
    ledger.escapedMassKg = planet.ledger.escapedWater * physics::LiquidEquivalentDensity;
    ledger.uncondensedMassKg = std::max(0.0, uncondensed - active);
    ledger.oceanMassKg = std::max(0.0, exchangeableLiquid - std::max(0.0, active - uncondensed));
    ledger.riverMassKg = running;
    air.waterLedger = ledger;
    syncWeatherLakes(air, std::move(lakes));
    air.waterLedger.initialMassKg = air.waterLedger.totalMassKg();
    initStormSystems(air, planet);
    return air;
}

void syncSpectralAirSurface(SpectralAir& air, const planet::Planet& planet) {
    air.rotation = planet.mantle.omega;
    air.volcanic.datumM = weatherDatum(planet);
    const double pressureRatio = planet.state.surfacePressurePa / air.referencePressurePa;
    for (double& pressure : air.pressure) pressure *= pressureRatio;
    air.referencePressurePa = planet.state.surfacePressurePa;
    air.gas = radiation::airColumnGas({planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5});
    air.tropopauseKelvin = planet::planetTropopauseKelvin(planet);
    projectWeatherSurface(air, planet);
    const GeologicalWaterTargets targets{
        (planet::rockWaterVolume(planet) + planet.ledger.iceSheetWater) * physics::LiquidEquivalentDensity,
        std::max(0.0, planet.ocean.surfaceWater) * physics::LiquidEquivalentDensity,
        planet.riverWater ? planet.riverWater->volumeM3 * physics::LiquidEquivalentDensity : 0.0,
        planet.ledger.escapedWater * physics::LiquidEquivalentDensity,
    };
    syncWeatherLakes(air, projectWeatherLakes(air, planet), targets);
}

} // namespace derivean::weather
