#include "game/type/WorldProjection.hpp"

#include <algorithm>
#include <cmath>

namespace derivean {

void projectSky(Game& game, Frame& frame, std::optional<double> standing, bool recentered) {
    const sim::Calendar& calendar = game.calendar;
    frame.calendar = calendar;
    frame.dayOfYear = sim::dayOfYear(calendar);
    frame.hour = sim::hourOfDay(calendar);

    const double groundY = standing.value_or(frame.eye[1] - PlayerEyeHeight);
    const sim::Vec3 ecefEye = sim::localToEcef(game.anchor, frame.eye[0], frame.eye[1], frame.eye[2]);
    const sim::Vec3 ecefGround = sim::localToEcef(game.anchor, frame.eye[0], groundY, frame.eye[2]);
    const sim::SphereSample sample = sim::sampleSphere(game.nature.sphere, ecefGround);

    const sim::Vec3 sunLocal = sim::ecefVectorToLocal(game.anchor, sample.sunDir);
    const sim::Vec3 moonLocal = sim::ecefVectorToLocal(game.anchor, sample.moonDir);
    const sim::Vec3 windLocal = sim::ecefVectorToLocal(game.anchor, sample.wind);

    frame.sun = {sunLocal.x, sunLocal.y, sunLocal.z};
    frame.moon = {moonLocal.x, moonLocal.y, moonLocal.z};

    const double precipMmH = sample.precipitation * 3.6e6;   // m/s → mm/h
    const double tempC = sample.temperature - 273.15;
    const double snowPack = tempC < 0.0 ? std::min(120.0, precipMmH * 12.0 + (sample.surface == Material::Snow ? 40.0 : 0.0)) : 0.0;
    frame.weather = {
        tempC,
        precipMmH * (1.0 - sample.snowShare),
        precipMmH * sample.snowShare,
        windLocal.x,
        windLocal.z,
        sample.cloudCover,
        sample.humidity,
        sample.pressure,
        snowPack,
        0.0,
    };

    const double eyeAlt = sim::length(ecefEye) - sim::PlanetRadius;
    frame.sphere = {
        sim::PlanetRadius,
        sample.seaLevel,
        {ecefEye.x, ecefEye.y, ecefEye.z},
        sample.latitude,
        sample.longitude,
        eyeAlt,
        {game.anchor.up.x, game.anchor.up.y, game.anchor.up.z},
        {game.anchor.east.x, game.anchor.east.y, game.anchor.east.z},
        {game.anchor.south.x, game.anchor.south.y, game.anchor.south.z},
        sample.digFloor,
        sample.dust,
        sample.solarIrradiance,
        recentered,
    };
}

} // namespace derivean
