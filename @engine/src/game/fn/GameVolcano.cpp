#include "planet/fn/SurfaceContext.hpp"
#include "game/type/GameVolcano.hpp"

#include "game/type/Game.hpp"
#include "weather/fn/SpectralAir.hpp"
#include "volcanism/fn/VolcanicAsh.hpp"
#include "volcanism/fn/VolcanicSource.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean {
namespace {

constexpr double ViewDistanceM = 220000.0;
constexpr double WaveDistanceM = 32000.0;
constexpr double AirGasConstant = 287.05;
constexpr double AirGamma = 1.4;
// Etna edifice parameters used by Sciotto et al. (2011), see credits/volcanism.md.
constexpr double RockWaveSpeed = 1800.0;
constexpr double EdificeDensity = 2500.0;
constexpr double GravityMs2 = 9.81;

double chordLimitSq(double radius) {
    const double halfAngle = radius / (2.0 * geometry::PlanetRadius);
    const double halfChord = std::sin(halfAngle);
    return 4.0 * halfChord * halfChord;
}

double arcDistance(double chordSq) {
    return 2.0 * geometry::PlanetRadius * std::asin(std::min(1.0, 0.5 * std::sqrt(chordSq)));
}

Position project(const geometry::TangentAnchor& anchor, geometry::Vec3 direction, double altitude) {
    const auto point = geometry::ecefToLocal(anchor, direction * (anchor.radius + altitude));
    return {point.x, point.y, point.z};
}

double waveEnvelope(double age, double duration) {
    if (age < 0.0 || age >= duration) return 0.0;
    return std::sin(std::numbers::pi * age / duration);
}

} // namespace

VolcanoWave volcanoWave(const seismology::GeoEvent& event, double groundDistanceM, double airDistanceM,
                        double ventRadiusM, double temperatureK, double pressurePa) {
    if (event.submarine || event.kind != seismology::GeoEventKind::Eruption || event.energyJoules <= 0.0) return {};
    const double c = std::sqrt(AirGamma * AirGasConstant * temperatureK);
    const double density = pressurePa / (AirGasConstant * temperatureK);
    const double duration = std::clamp(event.openingDurationSec, 0.45, 8.0);
    const double airRadius = std::max({airDistanceM, ventRadiusM, 1.0});
    const double rockRadius = std::max({groundDistanceM, ventRadiusM, 1.0});
    const double halfSphere = 2.0 * std::numbers::pi;
    // Johnson & Aster (2005), Eqs. 1–2. Invert the hemispherical wave-energy integrals with a
    // half-sine envelope, whose squared integral is duration / 2. Fractions are game calibration.
    const double airEnergy = 0.01 * event.energyJoules;
    const double rockEnergy = 0.003 * event.energyJoules;
    const double peakPa = std::sqrt(2.0 * airEnergy * density * c / (halfSphere * airRadius * airRadius * duration));
    const double peakVelocity = std::sqrt(2.0 * rockEnergy / (halfSphere * rockRadius * rockRadius
                                                          * duration * EdificeDensity * RockWaveSpeed));
    return {
        airDistanceM / c,
        groundDistanceM / RockWaveSpeed,
        std::min(peakPa, 0.05 * pressurePa),
        std::numbers::pi * peakVelocity / (duration * GravityMs2),
        duration,
        c,
    };
}

double projectVolcano(Game& game, Frame& frame, geometry::Vec3 observer, double temperatureK,
                      double pressurePa, bool discontinuity) {
    const auto& sphere = game.nature.sphere;
    const double now = sphere.instant.seconds;
    const VolcanicListener previous = game.volcanicListener;
    game.volcanicListener = {observer, frame.eye[1], now, previous.lastEvent};
    auto& geo = frame.geodynamics;

    const weather::VolcanicCloud cloud = volcanism::volcanicAshCloudAt(sphere.air, observer);
    if (cloud.opticalDepth > 0.0) {
        geo.eruptionCloudPos = project(game.anchor, cloud.unitDir, cloud.altitudeM);
        geo.eruptionCloudRadiusM = cloud.radiusM;
        geo.eruptionCloudThicknessM = cloud.thicknessM;
        geo.eruptionCloudTau = cloud.opticalDepth;
    }

    double bestSq = chordLimitSq(ViewDistanceM);
    const double waveSq = chordLimitSq(WaveDistanceM);
    const seismology::GeoEvent* nearest = nullptr;
    for (const auto& event : sphere.visibleEruptions) {
        if (event.submarine) continue;
        const auto offset = observer - event.unitDir;
        const double chordSq = geometry::dot(offset, offset);
        if (chordSq >= bestSq) continue;
        nearest = &event;
        bestSq = chordSq;
    }
    for (const auto& event : sphere.activeEvents) {
        if (event.kind != seismology::GeoEventKind::Eruption || event.submarine) continue;
        const auto offset = observer - event.unitDir;
        const double chordSq = geometry::dot(offset, offset);
        const double age = now - event.startSeconds;
        if (chordSq > waveSq || age < 0.0 || age > 155.0) continue;
        const auto source = project(game.anchor, event.unitDir, event.ventElevationM);
        const double groundDistance = arcDistance(chordSq);
        const double airDistance = std::hypot(groundDistance, frame.eye[1] - source[1]);
        const auto column = volcanism::plinianColumnOf(event);
        const auto wave = volcanoWave(event, groundDistance, airDistance, column.ventRadiusM, temperatureK, pressurePa);
        const double groundAge = age - wave.groundTravelSeconds;
        const double pga = wave.peakGroundG * waveEnvelope(groundAge, wave.durationSeconds);
        geo.seismicPgaG = std::max(geo.seismicPgaG, pga);
        geo.shakeIntensity = std::max(geo.shakeIntensity, std::clamp(std::sqrt(pga / 0.45), 0.0, 1.0));
        if (discontinuity || previous.calendar < 0.0 || previous.lastEvent == event.id
            || airDistance > WaveDistanceM || !(wave.peakOverpressurePa > 0.0)
            || age < wave.airTravelSeconds) continue;
        const auto previousOffset = previous.direction - event.unitDir;
        const double previousGroundDistance = arcDistance(geometry::dot(previousOffset, previousOffset));
        const double previousAirDistance = std::hypot(previousGroundDistance, previous.altitude - source[1]);
        if (previous.calendar - event.startSeconds >= previousAirDistance / wave.soundSpeedMs) continue;
        if (!frame.volcanicBlast || frame.volcanicBlast->overpressurePa < wave.peakOverpressurePa) {
            frame.volcanicBlast = VolcanicBlastArrival{source, wave.peakOverpressurePa, wave.soundSpeedMs, event.id};
        }
    }
    if (frame.volcanicBlast) game.volcanicListener.lastEvent = frame.volcanicBlast->eventId;
    if (!nearest) {
        if (cloud.opticalDepth > 0.0) {
            const auto air = weather::sampleAmbientSpectralAir(
                sphere.air, cloud.unitDir, cloud.altitudeM - sphere.air.volcanic.datumM);
            const auto wind = geometry::ecefVectorToLocal(game.anchor, air.wind);
            geo.eruptionWindX = wind.x;
            geo.eruptionWindZ = wind.z;
        }
        return 0.0;
    }

    const auto& event = *nearest;
    const auto column = volcanism::volcanicPlumeAt(sphere.air, event, now);
    const double age = std::max(0.0, now - event.startSeconds);
    const double opening = std::clamp(event.openingDurationSec, 0.45, 8.0);
    geo.eruptionVisible = column.heightM > 0.0 || (event.energyJoules > 0.0 && age < opening);
    geo.eruptionPos = project(game.anchor, event.unitDir, event.ventElevationM);
    geo.eruptionVei = event.magnitude;
    geo.eruptionHeightM = column.heightM;
    geo.eruptionRadiusM = column.umbrellaRadiusM;
    geo.eruptionAgeSec = age;
    geo.eruptionVentRadiusM = column.ventRadiusM;
    geo.eruptionVentTemperatureK = column.ventTemperatureK;
    geo.eruptionHeatPowerW = column.heatWatts;
    geo.eruptionFeedFraction = column.feedFraction;
    geo.eruptionRiseBaseM = column.riseBaseM;
    geo.eruptionUmbrellaHeightM = column.neutralHeightM;
    geo.eruptionUmbrellaThicknessM = column.umbrellaThicknessM;
    geo.eruptionUmbrellaTau = column.umbrellaOpticalDepth;
    geo.eruptionCloudSharesSource = cloud.opticalDepth > 0.0 && cloud.source == event.id;
    if (column.umbrellaRadiusM > 0.0) {
        geo.eruptionUmbrellaPos = project(game.anchor, column.umbrellaCentre, event.ventElevationM + column.neutralHeightM);
    } else {
        geo.eruptionUmbrellaPos = geo.eruptionPos;
    }
    const auto wind = geometry::ecefVectorToLocal(game.anchor, column.wind);
    geo.eruptionWindX = wind.x;
    geo.eruptionWindZ = wind.z;
    if (age < opening && event.energyJoules > 0.0) {
        geo.eruptionBlastStrength = std::clamp(std::sqrt(event.energyJoules / 1.0e10), 0.0, 1.0)
                                  * std::exp(-4.0 * age / opening) * (1.0 - age / opening);
        geo.eruptionBlastRadiusM = column.ventRadiusM + 75.0 * age;
    }

    const double distance = arcDistance(bestSq);
    if (age >= event.durationSec || event.magnitude < 3.0 || distance >= 65000.0) return 0.0;
    return std::clamp((event.magnitude - 2.5) * 0.28, 0.0, 0.85)
         * std::clamp(column.ashAloftKg / 1.0e6, 0.0, 1.0) * std::exp(-distance / 42000.0);
}

} // namespace derivean
