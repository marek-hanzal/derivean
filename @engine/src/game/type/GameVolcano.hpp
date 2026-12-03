#pragma once

#include "game/type/Frame.hpp"
#include "seismology/type/GeoEvents.hpp"

namespace derivean {

struct Game;

struct VolcanicListener {
    geometry::Vec3 direction;
    double altitude{};
    double calendar{-1.0};
    std::optional<uint64_t> lastEvent;
};

struct VolcanoWave {
    double airTravelSeconds{};
    double groundTravelSeconds{};
    double peakOverpressurePa{};
    double peakGroundG{};
    double durationSeconds{};
    double soundSpeedMs{};
};

VolcanoWave volcanoWave(const seismology::GeoEvent& event, double groundDistanceM, double airDistanceM,
                        double ventRadiusM, double temperatureK, double pressurePa);
double projectVolcano(Game& game, Frame& frame, geometry::Vec3 observer, double temperatureK,
                      double pressurePa, bool discontinuity);

} // namespace derivean
