#include "world-lava/fn/LavaRelief.hpp"

#include "world-lava/constant/LavaMesh.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <numbers>

namespace derivean::world {
namespace {

double stationRadiusMeters(std::size_t station) noexcept {
    return firstLavaRadiusMeters * (1U << ((station - 1) / lavaSectors));
}

Vector3Double bearing(const MaterialFrame& frame, std::size_t station) noexcept {
    const auto& [transverse, strike, up] = frame.axes;
    const auto sector = (station - 1) % lavaSectors;
    const double angle = (2. * std::numbers::pi / lavaSectors) * sector;
    return addVectors(scaleVector(transverse, std::cos(angle)), scaleVector(strike, std::sin(angle)));
}

} // namespace

Vector3Double lavaStationDirection(const MaterialFrame& frame, double referenceRadiusMeters,
                                   std::size_t station) noexcept {
    const auto& up = frame.axes[2];
    if (station == 0) {
        return up;
    }
    if (station >= lavaStations) {
        return {};
    }
    const double chord = stationRadiusMeters(station) / referenceRadiusMeters;
    if (!(chord > 0. && chord <= 2.)) {
        return {};
    }
    const double cosine = 1. - .5 * chord * chord;
    const double sine = chord * std::sqrt(1. - .25 * chord * chord);
    return normalizeVector(addVectors(scaleVector(up, cosine), scaleVector(bearing(frame, station), sine)));
}

LavaLobe lavaLobe(const MaterialFrame& frame, std::size_t station, double volumeCubicMeters) noexcept {
    const auto& up = frame.axes[2];
    // Integral of (1 - s²/b²)² over the chord disk is πb²/3.
    // Scale *both* faces to preserve the control volume's footprint.
    if (station == 0) {
        return {up, std::numbers::sqrt3 * .5 * firstLavaRadiusMeters, volumeCubicMeters};
    }
    if (station >= lavaStations) {
        return {};
    }
    const double radius = stationRadiusMeters(station);
    const double inner = station <= lavaSectors ? .5 : .75;
    return {up, std::numbers::sqrt3 * 1.5 * radius, volumeCubicMeters, std::numbers::sqrt3 * inner * radius,
            bearing(frame, station)};
}

} // namespace derivean::world
