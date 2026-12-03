#include "weather/fn/SpectralAir.hpp"

#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/fn/Frame.hpp"
#include "physics/constant/Earth.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "volcanism/fn/VolcanicAsh.hpp"
#include "volcanism/fn/VolcanicSource.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/StormSystems.hpp"
#include "weather/fn/WeatherGrid.hpp"

#include <array>
#include <cmath>

namespace derivean::weather {
namespace {

// Geographic wind components rotate around a pole even in a uniform physical wind.
// Average the polar ring in ECEF before projecting back onto the query's tangent plane.
geometry::Vec3 poleWind(const SpectralAir& air, size_t row) {
    const auto& b = air.basis;
    const bool hasLonTrig = b.cosLon.size() == size_t(b.nLon) && b.sinLon.size() == size_t(b.nLon);
    geometry::Vec3 wind{};
    for (int i = 0; i < b.nLon; ++i) {
        const double lon = double(i) * (2.0 * std::numbers::pi / b.nLon);
        const double x = hasLonTrig ? b.cosLon[size_t(i)] : core::exact::cos(lon);
        const double y = hasLonTrig ? b.sinLon[size_t(i)] : core::exact::sin(lon);
        const geometry::Vec3 east{-y, x, 0.0}, north{-b.mu[row] * x, -b.mu[row] * y, b.cosLat[row]};
        const size_t idx = row * size_t(b.nLon) + size_t(i);
        wind = wind + east * air.eastWind[idx] + north * air.northWind[idx];
    }
    return wind * (1.0 / b.nLon);
}

geometry::Vec3 sampleWind(const SpectralAir& air, WeatherRows rows, WeatherColumns columns, geometry::SurfaceFrame frame, geometry::Vec3 pole) {
    const double weight = rows.poleWeight;
    rows.poleWeight = 0.0;
    const double u = sampleWeatherGrid(air.basis, air.eastWind, rows, columns, 0.0);
    const double v = sampleWeatherGrid(air.basis, air.northWind, rows, columns, 0.0);
    const geometry::Vec3 tangentPole = frame.first * dot(pole, frame.first) + frame.second * dot(pole, frame.second);
    return (frame.first * u + frame.second * v) * (1.0 - weight) + tangentPole * weight;
}

} // namespace

geometry::Vec3 sampleSpectralAirWind(const SpectralAir& air, geometry::Vec3 unitDir, double altitude) {
    const geometry::Vec3 u = normalized(unitDir);
    const spectral::SpectralBasis& b = air.basis;
    const auto rows = weatherRows(b, core::exact::asin(std::clamp(u.z, -1.0, 1.0)));
    const auto columns = weatherColumns(b, core::exact::atan2(u.y, u.x));
    const geometry::SurfaceFrame frame = geometry::geographicFrame(u);
    const StormContribution storm = sampleStormSystems(air, u);
    const geometry::Vec3 pole = rows.poleWeight > 0.0 ? poleWind(air, rows.north) : geometry::Vec3{};
    const geometry::Vec3 wind = sampleWind(air, rows, columns, frame, pole) + frame.first * storm.dEast + frame.second * storm.dNorth;
    const double ground = sampleWeatherGrid(b, air.orography, rows, columns);
    const double agl = std::max(0.0, altitude - ground);
    const double blScale = 0.34 + 0.66 * std::clamp(agl / 1500.0, 0.0, 1.0);
    const double jetCap = 68.0 / std::max(68.0, length(wind));
    const double windScale = blScale * jetCap * std::clamp(0.85 + 0.25 * (altitude / 4000.0), 0.75, 1.8);
    return wind * windScale;
}

AirSample sampleAmbientSpectralAir(const SpectralAir& air, geometry::Vec3 unitDir, double altitude) {
    const geometry::Vec3 u = normalized(unitDir);
    const spectral::SpectralBasis& b = air.basis;
    const auto rows = weatherRows(b, core::exact::asin(std::clamp(u.z, -1.0, 1.0)));
    const auto columns = weatherColumns(b, core::exact::atan2(u.y, u.x));
    const auto sample = [&](const std::vector<double>& values) { return sampleWeatherGrid(b, values, rows, columns); };
    const geometry::SurfaceFrame frame = geometry::geographicFrame(u);
    const StormContribution storm = sampleStormSystems(air, u);
    const geometry::Vec3 pole = rows.poleWeight > 0.0 ? poleWind(air, rows.north) : geometry::Vec3{};
    const geometry::Vec3 wind = sampleWind(air, rows, columns, frame, pole) + frame.first * storm.dEast + frame.second * storm.dNorth;
    const double ground = sample(air.orography);
    const double dAlt = altitude - ground;
    const double agl = std::max(0.0, dAlt);
    const double blScale = 0.34 + 0.66 * std::clamp(agl / 1500.0, 0.0, 1.0);
    const double jetCap = 68.0 / std::max(68.0, length(wind));
    const double windScale = blScale * jetCap * std::clamp(0.85 + 0.25 * (altitude / 4000.0), 0.75, 1.8);

    const double surfT = std::max(50.0, sample(air.temperature));
    const double moisture = std::max(0.0, sample(air.moisture));
    const double pressureScale = std::max(0.0, air.referencePressurePa / StandardPressurePa);
    const double surfP = std::max(1.0, std::clamp(sample(air.pressure) + storm.dPressurePa * pressureScale,
                                                  93000.0 * pressureScale, 104800.0 * pressureScale));
    const double floorK = air.tropopauseKelvin > 0.0 ? air.tropopauseKelvin : 185.0;
    const radiation::AirThermalBasis basis = radiation::airThermalBasisAt(air.gas, surfT);
    const double dryLapse0 = physics::Gravity / basis.dryCpJkgK;
    const double groundP0 = radiation::groundPressureFromDatum(surfP, surfT, air.gas.dryGasConstantJkgK,
                                                               dryLapse0, ground, floorK);
    const double surfVapor0 = radiation::diluteSurfaceVapourFromSlope(air.gas, basis.saturationLogTemperatureSlope, dryLapse0, moisture);
    const auto station0 = radiation::airPointThermodynamicsAt(air.gas, basis, groundP0, surfT, surfVapor0);
    const double stormRhDelta = storm.cloudWeight * (storm.cloudTarget > 0.5 ? 0.28 : -0.18);
    const double rh0 = std::clamp(std::clamp(station0.relativeHumidity, 0.0, 1.0) + stormRhDelta, 0.05, 1.0);
    // Refine lapse rate and surface vapour once with the moist environmental lapse rate
    // (Ding & Pierrehumbert 2016) so RH and density reflect the actual column lapse rather than dryLapse.
    const double lapse0 = std::max(1.0e-6, std::fma(rh0, station0.pseudoadiabatKelvinPerM - station0.dryLapseKelvinPerM,
                                                    station0.dryLapseKelvinPerM));
    const double groundP1 = radiation::groundPressureFromDatum(surfP, surfT, station0.gasConstantJkgK, lapse0, ground, floorK);
    const auto station1 = radiation::airPointThermodynamicsAt(
        air.gas, basis, groundP1, surfT,
        radiation::diluteSurfaceVapourFromSlope(air.gas, basis.saturationLogTemperatureSlope, lapse0, moisture));
    const double rh = std::clamp(std::clamp(station1.relativeHumidity, 0.0, 1.0) + stormRhDelta, 0.05, 1.0);
    const double lapse = std::max(1.0e-6, std::fma(rh, station1.pseudoadiabatKelvinPerM - station1.dryLapseKelvinPerM,
                                                   station1.dryLapseKelvinPerM));
    const double groundPressurePa = radiation::groundPressureFromDatum(surfP, surfT, station1.gasConstantJkgK, lapse, ground, floorK);
    const auto station = radiation::airPointThermodynamicsAt(
        air.gas, basis, groundPressurePa, surfT,
        radiation::diluteSurfaceVapourFromSlope(air.gas, basis.saturationLogTemperatureSlope, lapse, moisture));
    const double temp = radiation::airTemperatureAtHeight(surfT, lapse, dAlt, floorK);
    const double pressure = altitude == 0.0
        ? surfP
        : radiation::airPressureAtHeight(groundPressurePa, surfT, station.gasConstantJkgK, lapse, dAlt, floorK);
    const double snowShare = std::clamp((275.15 - temp) / 4.0, 0.0, 1.0);
    const double baseCloud = sample(air.cloudCover);
    const double cloudCover = std::clamp(baseCloud + (storm.cloudTarget - baseCloud) * storm.cloudWeight, 0.0, 1.0);

    AirSample out;
    out.wind = wind * windScale;
    out.temperature = temp;
    out.pressure = pressure;
    out.seaLevelPressure = surfP;
    out.densityKgM3 = pressure / (station.gasConstantJkgK * temp);
    out.heatCapacityJkgK = station.heatCapacityJkgK;
    out.humidity = std::clamp(std::clamp(station.relativeHumidity, 0.0, 1.0) + stormRhDelta, 0.05, 1.0);
    out.precipitation = sample(air.precipitation);
    out.snowShare = snowShare;
    out.cloudCover = cloudCover;
    out.dust = sample(air.dust) * core::exact::exp(-std::max(0.0, altitude) / 3000.0);
    out.snowpack = air.snowpack.empty() ? 0.0 : sample(air.snowpack);
    out.soilMoisture = air.soilMoisture.empty() ? 0.0 : sample(air.soilMoisture);
    out.surfaceWater = air.surfaceWater.empty() ? 0.0 : sample(air.surfaceWater);
    return out;
}

AirSample sampleSpectralAirAt(const SpectralAir& air, geometry::Vec3 unitDir, double altitude,
                              std::span<const seismology::GeoEvent> sources, double calendarSeconds) {
    AirSample out = sampleAmbientSpectralAir(air, unitDir, altitude);
    const double ambientKelvin = out.temperature;
    const double aboveDatum = altitude + air.volcanic.datumM;
    const volcanism::VolcanicAirSample ash = volcanism::sampleVolcanicAir(air, unitDir, aboveDatum);
    out.volcanicAshOpticalDepth = ash.opticalDepth;
    out.dust += ash.ashKgM3;
    for (const seismology::GeoEvent& source : sources) {
        const auto effects = volcanism::volcanicEffectsAt(air, source, unitDir, aboveDatum, calendarSeconds);
        out.temperature += effects.temperatureDeltaK;
        out.humidity = std::min(1.0, out.humidity + effects.humidityDelta);
        out.cloudCover = std::min(1.0, out.cloudCover + effects.cloudDelta);
    }
    if (ambientKelvin > 0.0 && out.temperature > 0.0)
        out.densityKgM3 *= ambientKelvin / out.temperature;
    out.snowShare = std::clamp((275.15 - out.temperature) / 4.0, 0.0, 1.0);
    return out;
}

AirSample sampleSpectralAir(const SpectralAir& air, geometry::Vec3 unitDir, double altitude) {
    return sampleSpectralAirAt(air, unitDir, altitude, air.volcanic.sources, air.timeSeconds);
}

std::vector<uint8_t> packGlobalWeatherMap(const SpectralAir& air, double temperatureScale, core::Workers* workers) {
    const spectral::SpectralBasis& b = air.basis;
    const int W = GlobalWeatherWidth, H = GlobalWeatherLatRows;
    std::vector<uint8_t> out(size_t(W) * size_t(GlobalWeatherHeight) * 4u, 0u);
    const auto toByte = [](double value) {
        return uint8_t(std::lround(std::clamp(value, 0.0, 1.0) * 255.0));
    };
    struct LonEntry {
        double cosLon{};
        double sinLon{};
        WeatherColumns columns{};
    };
    std::array<LonEntry, GlobalWeatherWidth> lonTable{};
    for (int i = 0; i < W; ++i) {
        const double lon = -std::numbers::pi + ((double(i) + 0.5) / double(W)) * (2.0 * std::numbers::pi);
        lonTable[size_t(i)] = {core::exact::cos(lon), core::exact::sin(lon), weatherColumns(b, lon)};
    }
    const std::array fields{&air.cloudCover, &air.precipitation, &air.pressure, &air.temperature, &air.moisture, &air.vorticity};
    const double presNormScale = StandardPressurePa / air.referencePressurePa;
    const double stormPresScale = air.referencePressurePa / StandardPressurePa;
    const auto evalRows = [&](int beginJ, int endJ) {
        for (int j = beginJ; j < endJ; ++j) {
            const double lat = 0.5 * std::numbers::pi - ((double(j) + 0.5) / double(H)) * std::numbers::pi;
            const double sinL = core::exact::sin(lat), cosL = core::exact::cos(lat);
            const double coriolisSign = core::exact::tanh(sinL / 0.18);
            const auto rows = weatherRows(b, lat);
            std::array<double, fields.size()> poles{};
            geometry::Vec3 windAtPole{};
            if (rows.poleWeight > 0.0) {
                for (size_t k = 0; k < fields.size(); ++k) poles[k] = weatherRowMean(b, *fields[k], rows.north);
                windAtPole = poleWind(air, rows.north);
            }
            for (int i = 0; i < W; ++i) {
                const auto& le = lonTable[size_t(i)];
                const double x = le.cosLon, y = le.sinLon;
                const geometry::Vec3 uDir{cosL * x, cosL * y, sinL};
                const geometry::SurfaceFrame frame{{-y, x, 0.0}, {-sinL * x, -sinL * y, cosL}};
                const auto columns = le.columns;
                const StormContribution st = sampleStormSystems(air, uDir);
                const auto sample = [&](size_t k) { return sampleWeatherGrid(b, *fields[k], rows, columns, poles[k]); };
                const double baseCloud = sample(0);
                const double cloud = baseCloud + (st.cloudTarget - baseCloud) * st.cloudWeight;
                const double precipMmH = sample(1) * 3.6e6;
                const double rawP = sample(2);
                // Keep the radar palette relative to this planet's mean pressure.
                const double presHpa = (rawP * presNormScale + st.dPressurePa) * 0.01;
                const double tempK = sample(3);
                const double safeT = std::max(50.0, tempK);
                const double localPa = std::max(1.0, rawP + st.dPressurePa * stormPresScale);
                const radiation::AirThermalBasis basis = radiation::airThermalBasisAt(air.gas, safeT);
                const double dryLapse = physics::Gravity / basis.dryCpJkgK;
                const double mapMoist = std::max(0.0, sample(4));
                const auto moist0 = radiation::airPointThermodynamicsAt(
                    air.gas, basis, localPa, safeT,
                    radiation::diluteSurfaceVapourFromSlope(air.gas, basis.saturationLogTemperatureSlope, dryLapse, mapMoist));
                const double mapRh0 = std::clamp(moist0.relativeHumidity, 0.0, 1.0);
                const double mapLapse = std::max(1.0e-6, std::fma(mapRh0, moist0.pseudoadiabatKelvinPerM - moist0.dryLapseKelvinPerM,
                                                                  moist0.dryLapseKelvinPerM));
                const auto moist1 = radiation::airPointThermodynamicsAt(
                    air.gas, basis, localPa, safeT,
                    radiation::diluteSurfaceVapourFromSlope(air.gas, basis.saturationLogTemperatureSlope, mapLapse, mapMoist));
                const double rh = std::clamp(moist1.relativeHumidity + st.cloudWeight * 0.2, 0.0, 1.0);
                const geometry::Vec3 wind = sampleWind(air, rows, columns, frame, windAtPole);
                const double uEast = dot(wind, frame.first) + st.dEast;
                const double vNorth = dot(wind, frame.second) + st.dNorth;
                const double cycVort = coriolisSign * sample(5) + st.vorticity;

                const size_t top = (size_t(j) * size_t(W) + size_t(i)) * 4u;
                out[top] = toByte(cloud);
                out[top + 1] = toByte(std::sqrt(std::clamp(precipMmH / 24.0, 0.0, 1.0)));
                out[top + 2] = toByte((presHpa - 930.0) / 120.0);
                out[top + 3] = toByte(rh);

                const size_t bottom = (size_t(j + H) * size_t(W) + size_t(i)) * 4u;
                out[bottom] = toByte(uEast / 130.0 + 0.5);
                out[bottom + 1] = toByte(vNorth / 130.0 + 0.5);
                out[bottom + 2] = toByte(((tempK - 273.15) / temperatureScale + 45.0) / 90.0);
                out[bottom + 3] = toByte(cycVort / 1.2e-4 + 0.5);
            }
        }
    };
    if (workers && H >= 16) workers->parallelFor(H, evalRows, 8);
    else evalRows(0, H);
    return out;
}

} // namespace derivean::weather
