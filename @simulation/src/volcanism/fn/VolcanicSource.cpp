#include "volcanism/fn/VolcanicSource.hpp"

#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"
#include "geometry/constant/Sphere.hpp"
#include "petrology/constant/VolcanicRheology.hpp"
#include "physics/constant/Earth.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "volcanism/constant/VolcanicAsh.hpp"
#include "volcanism/type/PlinianColumn.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/SpectralAir.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::volcanism {
namespace {

constexpr double DenseRockKgM3 = 2600.0;
constexpr double HeatCapacityRock = 1000.0; // J kg⁻¹ K⁻¹ (Mastin 2014)
constexpr double AirHeatCapacity = 1005.0;
constexpr double SourceVelocity = 200.0; // m/s, mid-range of Mastin's 2014 Plumeria test sources
constexpr double MixtureDensity = 12.0;  // kg/m³, gameplay closure for unresolved vent cross-section
constexpr double Overpressure = 5e6;     // Pa, as in volcanic/fn/Chamber.cpp (Huppert and Woods 2002)
constexpr double CompressibilityBasalt = 2e-10;
constexpr double CompressibilityAndesite = 1e-9;
constexpr double CurrentLoft = 0.30;
constexpr double CalendarLimitSeconds = 1e15;

struct ChamberCycle {
    double volume, recharge, duration, first, period;
};

std::optional<ChamberCycle> chamberCycle(const seismology::GeoSite& site) {
    if (site.kind != seismology::GeoEventKind::Eruption || !(site.magmaSupplyM3S > 0.0) || !(site.chamberM3 > 0.0)) return {};
    const double volume = site.chamberM3 * Overpressure * (site.silicic ? CompressibilityAndesite : CompressibilityBasalt);
    const double recharge = volume / site.magmaSupplyM3S;
    const double duration = std::clamp(3600.0 * core::exact::pow(volume / 1e6, 0.32), 1200.0, 36.0 * 3600.0);
    const double first = site.chamberBirthSeconds + recharge;
    if (!std::isfinite(first)) return {};
    return ChamberCycle{volume, recharge, duration, first, recharge + duration};
}

seismology::GeoEvent release(const seismology::GeoSite& site, double volume, double duration, double start, int64_t sequence) {
    const petrology::Style& style = site.silicic ? petrology::AndesiteStyle : petrology::BasaltStyle;
    const double tephra = (double(style.cone) + style.flows + style.ash) * volume / 0.4;
    const double denseRate = volume / duration * DenseRockKgM3;
    seismology::GeoEvent event;
    event.id = core::hash(0x4552555054494f4eULL, site.cell, sequence);
    event.kind = seismology::GeoEventKind::Eruption;
    event.unitDir = site.unitDir;
    event.startSeconds = start;
    event.durationSec = duration;
    event.magnitude = std::clamp(core::exact::log10(tephra) - 4.0, 0.0, 8.0); // Newhall and Self 1982
    event.ventElevationM = site.ventElevationM;
    event.silicaMassFraction = site.silicaMassFraction > 0.0 ? site.silicaMassFraction : site.silicic ? 0.61 : 0.49;
    const double enriched = std::clamp((event.silicaMassFraction - 0.47) / 0.24, 0.0, 1.0);
    event.ventTemperatureK = std::lerp(1460.0, 1110.0, enriched)
        + 140.0 * std::clamp((0.47 - event.silicaMassFraction) / 0.06, 0.0, 1.0);
    event.eruptionRateKgS = denseRate * (double(style.cone) + style.flows + style.ash);
    event.openingDurationSec = std::clamp(std::sqrt(volume / 1e6) * 3.0, 0.5, 22.0);
    event.releasedVolumeM3 = volume;
    // Work released by the elastic overpressure dropping to its residual, plus the first jet.
    event.energyJoules = 0.5 * Overpressure * volume
        + 0.5 * event.eruptionRateKgS * event.openingDurationSec * SourceVelocity * SourceVelocity;
    const double ashFraction = 1.0 - style.lava - style.cone - (1.0 - CurrentLoft) * style.flows;
    event.ashRateKgS = site.submarine ? 0.0 : denseRate * ashFraction;
    // Explosive plume thermal flux and magmatic vapour come from the explosive tephra
    // mass eruption rate (Mastin 2014; Wallace 2005), not total effusive + explosive flux.
    event.heatWatts = site.submarine ? 0.0
        : event.eruptionRateKgS * HeatCapacityRock * std::max(0.0, event.ventTemperatureK - 288.0);
    event.vapourKgS = site.submarine ? 0.0
        : event.eruptionRateKgS * (site.silicic ? 0.04 : 0.007);
    event.submarine = site.submarine;
    event.cell = site.cell;
    event.silicic = site.silicic;
    return event;
}

} // namespace

std::optional<VolcanicForecast> volcanicForecast(const seismology::GeoSite& site, double now) {
    const auto cycle = chamberCycle(site);
    if (!cycle || !(std::abs(now) <= CalendarLimitSeconds) || cycle->first > CalendarLimitSeconds) return {};
    int64_t sequence = int64_t(std::max(0.0, std::floor((now - cycle->first) / cycle->period)));
    double start = cycle->first + double(sequence) * cycle->period;
    // Rounded large geological calendar offsets can put the computed phase a few ulp
    // to either side of the exact boundary used by the event catalog.
    if (sequence > 0 && start > now) start = cycle->first + double(--sequence) * cycle->period;
    if (cycle->first + double(sequence + 1) * cycle->period <= now)
        start = cycle->first + double(++sequence) * cycle->period;
    const bool ongoing = now >= start && now < start + cycle->duration;
    if (!ongoing && now >= start) start = cycle->first + double(++sequence) * cycle->period;
    // A valid geologic vent can recharge outside the supported live calendar.
    if (!(std::abs(start) <= CalendarLimitSeconds)) return {};
    const double progress = ongoing ? 1.0 - (now - start) / cycle->duration
                                    : 1.0 - (start - now) / cycle->recharge;
    std::optional<seismology::GeoEvent> previous;
    if (sequence > 0) previous = release(site, cycle->volume, cycle->duration,
                                         cycle->first + double(sequence - 1) * cycle->period, sequence - 1);
    return VolcanicForecast{release(site, cycle->volume, cycle->duration, start, sequence), std::move(previous), ongoing,
                            Overpressure * std::clamp(progress, 0.0, 1.0), Overpressure, site.magmaSupplyM3S};
}

VolcanicFlowStages volcanicFlowStages(const seismology::GeoEvent& event) {
    if (event.kind != seismology::GeoEventKind::Eruption || event.durationSec <= 0.0) return {};
    const petrology::Style& style = event.silicic ? petrology::AndesiteStyle : petrology::BasaltStyle;
    const double lavaM3 = style.lava * event.releasedVolumeM3;
    // Same effusion-rate closure as volcanic/fn/Outbreak.cpp. The explosive column
    // precedes slower effusive drainage. Primitive magmas drain more readily.
    const double lavaRate = (event.silicic ? 2.0 : 50.0) * std::sqrt(lavaM3 / 1e8);
    const double collapseDelay = std::min(120.0, plinianColumnOf(event).heightM / 150.0);
    return {event.startSeconds + event.durationSec, lavaRate > 0.0 ? lavaM3 / lavaRate : 0.0, lavaRate,
            event.startSeconds + collapseDelay, event.durationSec, (1.0 - CurrentLoft) * style.flows * event.releasedVolumeM3 / event.durationSec,
            style.cone * event.releasedVolumeM3 / event.durationSec};
}

void appendEruptions(std::span<const seismology::GeoSite> sites, double from, double to, std::vector<seismology::GeoEvent>& events) {
    if (!std::isfinite(from) || !std::isfinite(to) || !(from < to)
        || std::max(std::abs(from), std::abs(to)) > CalendarLimitSeconds) return;
    for (const seismology::GeoSite& site : sites) {
        const auto cycle = chamberCycle(site);
        if (!cycle) continue;
        // Chamber walls deform during drainage; loading starts again once pressure has relaxed.
        // Discharge grows sublinearly in duration as larger conduits sustain higher flow.
        const auto& [volume, recharge, duration, first, period] = *cycle;
        if (first >= to) continue;
        int64_t sequence = int64_t(std::max(0.0, std::floor((from - first - duration) / period)));
        for (double start = first + double(sequence) * period; start < to; start = first + double(++sequence) * period) {
            if (start + duration > from) events.push_back(release(site, volume, duration, start, sequence));
        }
    }
}

PlinianColumn plinianColumnOf(const seismology::GeoEvent& eruption) {
    if (eruption.kind != seismology::GeoEventKind::Eruption || eruption.submarine || !(eruption.eruptionRateKgS > 0.0)) return {};
    // Mastin et al. (2009): height from dense-rock flux of the explosive phase.
    const double height = std::clamp(2000.0 * core::exact::pow(eruption.eruptionRateKgS / DenseRockKgM3, 0.241), 100.0, 45'000.0);
    const double radius = std::sqrt(eruption.eruptionRateKgS / (std::numbers::pi * SourceVelocity * MixtureDensity));
    return {.heightM = height, .umbrellaRadiusM = 0.15 * height, .ventRadiusM = radius,
            .neutralHeightM = 0.78 * height, .umbrellaThicknessM = 0.16 * height,
            .heatWatts = eruption.heatWatts, .ventTemperatureK = eruption.ventTemperatureK,
            .umbrellaCentre = eruption.unitDir, .feedFraction = 1.0};
}

PlinianColumn volcanicPlumeAt(const weather::SpectralAir& air, const seismology::GeoEvent& eruption, double calendarSeconds) {
    PlinianColumn column = plinianColumnOf(eruption);
    const double age = calendarSeconds - eruption.startSeconds;
    if (column.heightM <= 0.0 || age < 0.0 || age >= eruption.durationSec + VolcanicColumnTailSeconds) return {};
    const double feedAge = std::min(age, eruption.durationSec);
    const double after = age - feedAge;
    const double riseTime = column.heightM / 40.0;
    const double rise = std::min(1.0, feedAge / riseTime);
    const double spreadAge = std::max(0.0, feedAge - riseTime * 0.78);
    const double windHeight = eruption.ventElevationM + column.neutralHeightM * rise;
    column.wind = weather::sampleSpectralAirWind(air, eruption.unitDir, windHeight - air.volcanic.datumM);
    const double drift = 0.55 * std::min(feedAge, riseTime) + after;
    column.umbrellaCentre = normalized(eruption.unitDir + column.wind * (drift / geometry::PlanetRadius));

    // Mastin and Van Eaton (2020), Equations 1–2. Sample actual Brunt-Vaisala stability N
    // from SpectralAir across the neutral buoyancy layer rather than hardcoding 0.020 s^-1.
    double stability = 0.014;
    if (air.basis.nLat > 0) {
        constexpr double dz = 2000.0;
        const double zLow = std::max(air.volcanic.datumM, windHeight - dz);
        const double zHigh = std::max(zLow + 200.0, windHeight + dz);
        const auto low = weather::sampleAmbientSpectralAir(air, eruption.unitDir, zLow - air.volcanic.datumM);
        const auto high = weather::sampleAmbientSpectralAir(air, eruption.unitDir, zHigh - air.volcanic.datumM);
        const double tMid = std::max(150.0, 0.5 * (low.temperature + high.temperature));
        const double dTdz = (high.temperature - low.temperature) / (zHigh - zLow);
        const double nSq = (physics::Gravity / tMid) * (dTdz + physics::Gravity / AirHeatCapacity);
        stability = std::clamp(std::sqrt(std::max(1.0e-5, nSq)), 0.006, 0.030);
    }
    const double shape = 0.2 - 0.10 * std::abs(eruption.unitDir.z);
    const double mer = eruption.eruptionRateKgS;
    const double volumeFlux = 570.0 * std::sqrt(0.1) * core::exact::pow(mer, 0.75) / core::exact::pow(stability, 1.25);
    const double exchange = std::max(1.0, length(column.wind));
    const double residence = std::clamp(column.heightM * 0.65 / exchange, 150.0, 2400.0);
    const double ageHere = residence * -core::exact::expm1(-spreadAge / residence);
    const double radius = core::exact::cbrt(3.0 * shape * stability * volumeFlux * ageHere * ageHere / (2.0 * std::numbers::pi));
    const double gravitySpeed = (2.0 / 3.0) * radius / std::max(ageHere, 1.0);
    const double umbrellaWeight = mer / (mer + 1e6) * gravitySpeed / (gravitySpeed + exchange);
    column.heightM *= rise;
    column.neutralHeightM *= rise;
    column.umbrellaRadiusM = column.umbrellaRadiusM * rise + radius * umbrellaWeight;
    column.umbrellaThicknessM *= rise;
    const double tail = after / VolcanicColumnTailSeconds;
    column.feedFraction = 1.0 - tail * tail * (3.0 - 2.0 * tail);
    column.riseBaseM = after > 0.0 ? std::min(column.neutralHeightM, after * 40.0) : 0.0;
    if (age >= eruption.durationSec) column.heatWatts = column.ventTemperatureK = 0.0;
    // The upper canopy retains mainly fine dust. A stronger gravity current also holds some
    // sand-size ash. Strong wind strips weak plumes, which then show an advected trail.
    const auto& grit = AshGrains[1];
    const auto& fine = AshGrains[2];
    const double fineRetention = fine.share * (0.02 + 0.98 * umbrellaWeight);
    const double gritRetention = grit.share * 0.07 * umbrellaWeight * umbrellaWeight;
    const double given = eruption.ashRateKgS * ageHere * column.feedFraction;
    column.ashAloftKg = given * (fineRetention + gritRetention);
    const double extinctionArea = given * (fineRetention * fine.extinctionM2Kg + gritRetention * grit.extinctionM2Kg);
    column.umbrellaOpticalDepth = extinctionArea
        / (std::numbers::pi * std::max(1.0, column.umbrellaRadiusM * column.umbrellaRadiusM));
    return column;
}

weather::VolcanicEffects volcanicEffectsAt(const weather::SpectralAir& air, const seismology::GeoEvent& eruption, geometry::Vec3 dir,
                                  double altitude, double calendarSeconds) {
    if (eruption.kind != seismology::GeoEventKind::Eruption || eruption.submarine || calendarSeconds < eruption.startSeconds
        || calendarSeconds >= eruption.startSeconds + eruption.durationSec) return {};
    const geometry::Vec3 chord = (dir - eruption.unitDir) * geometry::PlanetRadius;
    const double distance = dot(chord, chord);
    if (distance > 80'000.0 * 80'000.0) return {};
    const PlinianColumn base = plinianColumnOf(eruption);
    if (base.heightM <= 0.0) return {};
    const double height = std::max(0.0, altitude - eruption.ventElevationM);
    const double sigma = std::max(30.0, base.ventRadiusM * 3.0) + height * 0.18;
    const double reach = 4.0 * sigma + 0.9 * height;
    const double age = calendarSeconds - eruption.startSeconds;
    if (distance > reach * reach || height > std::min(base.heightM, age * 40.0)) return {};
    const auto ambient = weather::sampleAmbientSpectralAir(air, eruption.unitDir, altitude - air.volcanic.datumM);
    const geometry::Vec3 offset = chord - ambient.wind * (height / 48.0);
    const double mixingArea = 2.0 * std::numbers::pi * sigma * sigma;
    const double envelope = core::exact::exp(-0.5 * dot(offset, offset) / (sigma * sigma));
    // Sample actual ambient air density rho = P / (R_d T) and saturation specific humidity
    // q_sat(T, P) using Murphy & Koop (2005) Eq. 7 ice sublimation below 273.16 K and IAPWS
    // above 273.16 K so stratospheric plumes never suffer sea-level or triple-point q_sat bias.
    constexpr double DryAirGasConstant = 287.058;
    const double ambT = std::max(120.0, ambient.temperature);
    const double ambP = ambient.pressure > 1.0 ? ambient.pressure : 101325.0;
    const double rhoAir = std::clamp(ambP / (DryAirGasConstant * ambT), 1.0e-3, 100.0);
    const double airflow = rhoAir * mixingArea * (std::max(2.0, length(ambient.wind)) + 8.0);
    const double thermal = eruption.heatWatts / (airflow * AirHeatCapacity);
    const double eSat = ambT < 273.16
        ? core::exact::exp(9.550426 - 5723.265 / ambT + 3.53068 * core::exact::log(ambT) - 0.00728332 * ambT)
        : radiation::waterPhaseAt(ambT, 1.0e8).vaporPa;
    const double qSat = std::max(1.0e-7, 0.622 * eSat / std::max(100.0, ambP - 0.378 * eSat));
    const double humidity = std::clamp((eruption.vapourKgS / airflow) / qSat, 0.0, 4.0);
    const double condense = std::clamp((273.15 - ambT) / 25.0, 0.0, 1.0) * std::clamp(humidity * 4.0, 0.0, 1.0);
    return {std::clamp(thermal, 0.0, std::max(0.0, eruption.ventTemperatureK - ambT)) * envelope,
            humidity * envelope, condense * envelope};
}

} // namespace derivean::volcanism
