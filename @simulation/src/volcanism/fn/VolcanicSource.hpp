#pragma once

#include "seismology/type/GeoEvents.hpp"
#include "volcanism/type/PlinianColumn.hpp"
#include "weather/type/SpectralAir.hpp"
#include "weather/type/VolcanicAir.hpp"

#include <optional>
#include <span>
#include <vector>

namespace derivean::volcanism {

inline constexpr double VolcanicColumnTailSeconds = 240.0;

struct VolcanicForecast {
    seismology::GeoEvent event;
    std::optional<seismology::GeoEvent> previous;
    bool ongoing{};
    double pressurePa{}, thresholdPa{}, magmaSupplyM3S{};
};

struct VolcanicFlowStages {
    double lavaStartSeconds{}, lavaDurationSeconds{}, lavaRateM3S{};
    double pyroclastStartSeconds{}, pyroclastDurationSeconds{}, pyroclastRateM3S{};
    double proximalRateM3S{};
};

std::optional<VolcanicForecast> volcanicForecast(const seismology::GeoSite& site, double now);
VolcanicFlowStages volcanicFlowStages(const seismology::GeoEvent& event);

// Exhausts each overpressured chamber and recharges continuously from its geological supply.
// Includes eruptions overlapping the half-open interval even when they started earlier.
void appendEruptions(std::span<const seismology::GeoSite> sites, double from, double to, std::vector<seismology::GeoEvent>& events);

PlinianColumn plinianColumnOf(const seismology::GeoEvent& eruption);
PlinianColumn volcanicPlumeAt(const weather::SpectralAir& air, const seismology::GeoEvent& eruption, double calendarSeconds);
weather::VolcanicEffects volcanicEffectsAt(const weather::SpectralAir& air, const seismology::GeoEvent& eruption, geometry::Vec3 unitDir,
                                           double altitude, double calendarSeconds);

} // namespace derivean::volcanism
