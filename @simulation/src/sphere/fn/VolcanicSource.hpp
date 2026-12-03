#pragma once

#include "sphere/type/GeoEvents.hpp"
#include "sphere/type/SpectralAir.hpp"

#include <span>
#include <optional>
#include <vector>

namespace derivean::sim {

inline constexpr double VolcanicColumnTailSeconds = 240.0;

struct VolcanicForecast {
    GeoEvent event;
    std::optional<GeoEvent> previous;
    bool ongoing{};
    double pressurePa{}, thresholdPa{}, magmaSupplyM3S{};
};

struct VolcanicFlowStages {
    double lavaStartSeconds{}, lavaDurationSeconds{}, lavaRateM3S{};
    double pyroclastStartSeconds{}, pyroclastDurationSeconds{}, pyroclastRateM3S{};
    double proximalRateM3S{};
};

std::optional<VolcanicForecast> volcanicForecast(const GeoSite& site, double now);
VolcanicFlowStages volcanicFlowStages(const GeoEvent& event);

// Exhausts each overpressured chamber and recharges continuously from its geological supply.
// Includes eruptions overlapping the half-open interval even when they started earlier.
void appendEruptions(std::span<const GeoSite> sites, double from, double to, std::vector<GeoEvent>& events);

PlinianColumn plinianColumnOf(const GeoEvent& eruption);
PlinianColumn volcanicPlumeAt(const SpectralAir& air, const GeoEvent& eruption, double calendarSeconds);
VolcanicEffects volcanicEffectsAt(const SpectralAir& air, const GeoEvent& eruption, geometry::Vec3 unitDir,
                                 double altitude, double calendarSeconds);

} // namespace derivean::sim
