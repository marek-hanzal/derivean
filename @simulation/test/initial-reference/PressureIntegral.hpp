#pragma once
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "initial-reference/Reduced.hpp"
#include "initial-reference/Section.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>
#include <span>
#include <stdexcept>
#include <vector>

namespace derivean::simulation::test::initialReference {
using Profile = std::vector<Section>;
inline constexpr double gravitation = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;

inline Reduced advance(Reduced state, double distance, Reduced slope) {
    return {state.radiusOverCoordinateMeters + distance * slope.radiusOverCoordinateMeters,
            state.massOverCoordinateCubedKilograms + distance * slope.massOverCoordinateCubedKilograms,
            state.internalEnergyJoules + distance * slope.internalEnergyJoules,
            state.gravitationalEnergyJoules + distance * slope.gravitationalEnergyJoules};
}

// Seager et al. (2007), (1)-(3), in pressure coordinates. The material returns v and u for a kilogram.
inline Profile integrate(double centralPressure, std::span<const double> breaksPascals, unsigned resolution,
                         const auto& material) {
    constexpr double area = 4 * std::numbers::pi;
    if (!(centralPressure > 0) || resolution == 0 || breaksPascals.empty() || breaksPascals.back() != 0) {
        throw std::runtime_error("Need positive central pressure and resolution, with final interface at zero Pa");
    }
    const double centralVolume = material(centralPressure).first;
    const double scale = std::sqrt(6 * centralPressure / (area * gravitation)) * centralVolume;
    Reduced state{scale, area * scale * scale * scale / (3 * centralVolume)};
    const auto derivative = [&](double coordinate, Reduced sample) -> Reduced {
        if (coordinate == 0) {
            return {};
        }
        const auto [volume, energy] = material(centralPressure * (1 - coordinate * coordinate));
        const double radius = sample.radiusOverCoordinateMeters;
        const double mass = sample.massOverCoordinateCubedKilograms;
        const double radialFactor = 2 * centralPressure * radius * radius / (gravitation * mass);
        const double massFactor = area * radius * radius * radialFactor;
        const double square = coordinate * coordinate;
        return {(radialFactor * volume - radius) / coordinate, (massFactor - 3 * mass) / coordinate,
                square * massFactor * energy, -square * square * massFactor * gravitation * mass / radius};
    };

    Profile profile{{centralPressure, 0, 0, 0, 0}};
    double begin = 0;
    for (double pressure : breaksPascals) {
        if (pressure >= centralPressure) {
            continue;
        }
        const double end = std::sqrt(1 - pressure / centralPressure);
        if (!(begin < end && end <= 1)) {
            throw std::runtime_error(
                std::format("Unordered pressure section {} Pa from {} Pa", pressure, centralPressure));
        }
        // The low-pressure liquid compresses rapidly. Refine the last interval separately.
        const auto uniformSteps = static_cast<unsigned>(std::ceil((end - begin) * resolution));
        const auto steps = pressure == 0 ? std::max(uniformSteps, resolution / 4) : uniformSteps;
        const double width = (end - begin) / steps;
        for (unsigned index = 0; index < steps; ++index) {
            // Ralston (1962), (4.10)-(4.11). The last stage stays inside the body.
            const double start = begin + index * width;
            const auto first = derivative(start, state);
            const auto middle = derivative(start + width / 2, advance(state, width / 2, first));
            const auto last = derivative(start + width * .75, advance(state, width * .75, middle));
            state = advance(advance(advance(state, width * 2 / 9, first), width / 3, middle), width * 4 / 9, last);
            const double coordinate = index + 1 == steps ? end : start + width;
            const double radius = coordinate * state.radiusOverCoordinateMeters;
            const double mass = coordinate * coordinate * coordinate * state.massOverCoordinateCubedKilograms;
            const double localPressure =
                index + 1 == steps ? pressure : centralPressure * (1 - coordinate * coordinate);
            if (!(mass > profile.back().massKilograms && radius > profile.back().radiusMeters &&
                  localPressure < profile.back().pressurePascals && std::isfinite(state.internalEnergyJoules) &&
                  std::isfinite(state.gravitationalEnergyJoules))) {
                throw std::runtime_error(
                    std::format("Invalid section at {} Pa, {} kg, {} m", localPressure, mass, radius));
            }
            profile.push_back(
                {localPressure, radius, mass, state.internalEnergyJoules, state.gravitationalEnergyJoules});
        }
        begin = end;
    }
    return profile;
}
} // namespace derivean::simulation::test::initialReference
