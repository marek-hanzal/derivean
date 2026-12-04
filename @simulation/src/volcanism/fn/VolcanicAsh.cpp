#include "volcanism/fn/VolcanicAsh.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "volcanism/constant/VolcanicAsh.hpp"
#include "volcanism/fn/VolcanicFlow.hpp"
#include "volcanism/fn/VolcanicSource.hpp"
#include "volcanism/type/PlinianColumn.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/SpectralAir.hpp"
#include "weather/fn/WeatherGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::volcanism {
namespace {

constexpr double GroundClearanceM = 3.0;
constexpr double MaxSigmaM = 150'000.0;
constexpr double FallWetCoefficient = 600.0; // (m water)⁻¹; wet aggregation parameterization
constexpr double MinimumAirborneKg = 0.01;

double surfaceOf(const VolcanicAshContext& ctx, geometry::Vec3 dir) {
    const auto surface = ctx.surface(dir, 150.0);
    return std::max(surface.ground, surface.water);
}

void transportPuff(weather::SpectralAir& air, const VolcanicAshContext& ctx, weather::VolcanicAshPuff& puff, double dt) {
    const AshGrainClass& grain = AshGrains[puff.grain];
    const weather::AirSample ambient = weather::sampleAmbientSpectralAir(air, puff.unitDir, puff.altitudeM - air.volcanic.datumM);
    // The trajectory intersects the sampled ground or water surface. Coarse material can land
    // within one weather interval, so use its actual travel time to impact for the wind drift.
    const double settling = grain.settlingMS;
    const auto directionAt = [&](double time) { return normalized(puff.unitDir + ambient.wind * (time / geometry::PlanetRadius)); };
    const auto clearance = [&](double time) {
        return puff.altitudeM - settling * time - GroundClearanceM - surfaceOf(ctx, directionAt(time));
    };
    double travel = dt;
    const double startClear = clearance(0.0);
    if (startClear <= 0.0) {
        travel = 0.0;
    } else {
        const double mid = 0.5 * dt;
        const double midClear = clearance(mid);
        const double endClear = midClear > 0.0 ? clearance(dt) : 0.0;
        if (midClear <= 0.0 || endClear <= 0.0) {
            double lo = midClear <= 0.0 ? 0.0 : mid;
            double hi = midClear <= 0.0 ? mid : dt;
            // Bound the first visible terrain intersection to a fraction of a weather step.
            for (int i = 0; i < 6; ++i) {
                const double trial = 0.5 * (lo + hi);
                if (clearance(trial) > 0.0) lo = trial;
                else hi = trial;
            }
            travel = 0.5 * (lo + hi);
        }
    }
    const geometry::Vec3 destination = directionAt(travel);
    const bool impact = travel < dt;
    const double newSigmaM = std::min(MaxSigmaM, std::sqrt(puff.sigmaM * puff.sigmaM + 2.0 * grain.diffusivityM2S * travel));
    // Rain removes fine suspended ash as it falls and speeds the clearance of proximal particles.
    const double troposphere = std::clamp((14'000.0 - (puff.altitudeM - air.volcanic.datumM)) / 7000.0, 0.0, 1.0);
    const double wetRemainder = impact ? 0.0 : puff.massKg * core::exact::exp(-FallWetCoefficient * ambient.precipitation * travel * troposphere);
    const double remaining = wetRemainder > MinimumAirborneKg ? wetRemainder : 0.0;
    const double fallen = puff.massKg - remaining;
    if (fallen > 0.0) {
        const geometry::Vec3 deposit = impact ? destination : directionAt(0.5 * travel);
        recordVolcanicFall(air.volcanic, deposit, newSigmaM, fallen);
    }
    puff.unitDir = destination;
    puff.sigmaM = newSigmaM;
    puff.altitudeM -= settling * travel;
    puff.massKg = remaining;
}

void emit(weather::SpectralAir& air, const VolcanicAshContext& ctx, const seismology::GeoEvent& source, double from, double to) {
    if (source.ashRateKgS <= 0.0) return;
    const double first = std::max(from, source.startSeconds);
    const double end = std::min(to, source.startSeconds + source.durationSec);
    if (!(end > first)) return;
    const double mid = 0.5 * (first + end);
    const PlinianColumn column = volcanicPlumeAt(air, source, mid);
    const double mass = source.ashRateKgS * (end - first);
    air.volcanic.emittedKg += mass;
    for (size_t i = 0; i < AshGrains.size(); ++i) {
        const AshGrainClass& grain = AshGrains[i];
        const double h = std::max(12.0, grain.injectionShare * column.heightM);
        const double radius = 180.0 + h * 0.13 + grain.injectionShare * column.umbrellaRadiusM * 0.55;
        const geometry::Vec3 drift = column.wind * (h / (60.0 * geometry::PlanetRadius));
        weather::VolcanicAshPuff puff{normalized(source.unitDir + drift), source.ventElevationM + h,
                            radius, mass * grain.share, source.id, uint8_t(i)};
        transportPuff(air, ctx, puff, to - mid);
        if (puff.massKg > 0.0) air.volcanic.puffs.push_back(puff);
    }
}

void projectOpticalDepth(weather::SpectralAir& air) {
    const auto& basis = air.basis;
    auto& grid = air.volcanic.gridOpticalDepth;
    if (air.volcanic.puffs.empty()) { grid.clear(); return; }
    grid.assign(size_t(basis.nLon) * size_t(basis.nLat), 0.0);
    const double areaScale = 2.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius / basis.nLon;
    for (const weather::VolcanicAshPuff& puff : air.volcanic.puffs) {
        // Deposit column-integrated extinction onto nearby Gaussian nodes by area. This
        // footprint is only for weather energetics; local optics retain the real puff sizes.
        const double ext = AshGrains[puff.grain].extinctionM2Kg * puff.massKg;
        const auto rows = weather::weatherRows(basis, core::exact::asin(std::clamp(puff.unitDir.z, -1.0, 1.0)));
        const auto columns = weather::weatherColumns(basis, core::exact::atan2(puff.unitDir.y, puff.unitDir.x));
        const auto accumulate = [&](size_t row, size_t col, double fraction) {
            grid[row * size_t(basis.nLon) + col] += ext * fraction / (areaScale * basis.weight[row]);
        };
        const double northWeight = 1.0 - rows.southWeight;
        const double westWeight = 1.0 - columns.eastWeight;
        accumulate(rows.north, columns.west, northWeight * westWeight);
        accumulate(rows.north, columns.east, northWeight * columns.eastWeight);
        accumulate(rows.south, columns.west, rows.southWeight * westWeight);
        accumulate(rows.south, columns.east, rows.southWeight * columns.eastWeight);
    }
}

} // namespace

void advanceVolcanicForcing(weather::SpectralAir& air, const VolcanicAshContext& ctx,
                            std::span<const seismology::GeoSite> sites, double start, double dt) {
    if (!(dt > 0.0) || !std::isfinite(dt)) return;
    weather::VolcanicAir& volcanic = air.volcanic;
    volcanic.datumM = ctx.weatherDatumM;
    const double end = start + dt;
    volcanic.sources.clear();
    appendEruptions(sites, start, std::nextafter(end, end + 1.0), volcanic.sources);
    if (ctx.volcanicDeposits)
        for (auto& source : volcanic.sources) source.ventElevationM = volcanicMouthElevation(ctx.volcanicDeposits, source);
    if (volcanic.sources.empty() && volcanic.puffs.empty()) return;
    const double before = volcanic.fallenKg;
    for (double from = start; from < end;) {
        const double to = std::min(end, from + weather::WeatherStepSeconds);
        for (weather::VolcanicAshPuff& puff : volcanic.puffs) transportPuff(air, ctx, puff, to - from);
        std::erase_if(volcanic.puffs, [](const weather::VolcanicAshPuff& puff) { return puff.massKg <= 0.0; });
        for (const seismology::GeoEvent& event : volcanic.sources) emit(air, ctx, event, from, to);
        from = to;
    }
    if (volcanic.fallenKg > before) ++volcanic.fallRevision;
    projectOpticalDepth(air);
}


weather::AirSample sampleVolcanicSpectralAir(const weather::SpectralAir& air, geometry::Vec3 unitDir, double altitude,
                                             std::span<const seismology::GeoEvent> sources, double calendarSeconds) {
    weather::AirSample out = weather::sampleAmbientSpectralAir(air, unitDir, altitude);
    const double ambientKelvin = out.temperature;
    const double aboveDatum = altitude + air.volcanic.datumM;
    const weather::VolcanicAirSample ash = sampleVolcanicAir(air, unitDir, aboveDatum);
    out.volcanicAshOpticalDepth = ash.opticalDepth;
    out.dust += ash.ashKgM3;
    for (const seismology::GeoEvent& source : sources) {
        const auto effects = volcanicEffectsAt(air, source, unitDir, aboveDatum, calendarSeconds);
        out.temperature += effects.temperatureDeltaK;
        out.humidity = std::min(1.0, out.humidity + effects.humidityDelta);
        out.cloudCover = std::min(1.0, out.cloudCover + effects.cloudDelta);
    }
    if (ambientKelvin > 0.0 && out.temperature > 0.0)
        out.densityKgM3 *= ambientKelvin / out.temperature;
    out.snowShare = std::clamp((275.15 - out.temperature) / 4.0, 0.0, 1.0);
    return out;
}

} // namespace derivean::volcanism
