#pragma once

#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"
#include "planet-motion/schema/MotionError.hpp"
#include "planet-motion/schema/MotionResult.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <array>
#include <cmath>
#include <concepts>
#include <expected>
#include <format>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace derivean::simulation::test::motionReference::layers {
using world::Vector3Double;

inline constexpr Vector3Double centerMeters{0.5, 0.5, 0.5};
// Independent check on energy exchange in the layer and contact fixtures (docs/motion-layers.md).
inline constexpr double relativeEnergyTolerance = 0.001;
inline constexpr double rounding = 512 * std::numeric_limits<double>::epsilon();

inline void require(bool condition, std::string_view message) {
    if (!condition) {
        throw std::runtime_error(std::string(message));
    }
}

template <typename Value, typename Error>
Value checked(std::expected<Value, Error> result, std::string_view operation) {
    if (!result) {
        const auto& error = result.error();
        if constexpr (std::same_as<Error, motion::MotionError>) {
            throw std::runtime_error(std::format("{} at {} s, point {}: {}", operation, error.elapsedSeconds,
                                                 error.point ? std::to_string(*error.point) : "unknown", error.reason));
        } else {
            throw std::runtime_error(std::format("{}: {}", operation, error));
        }
    }
    return std::move(*result);
}

inline void compare(double actual, double expected, double tolerance, std::string_view quantity) {
    if (!(std::abs(actual - expected) <= tolerance)) {
        throw std::runtime_error(
            std::format("{} measured {}, expected {} +/- {}", quantity, actual, expected, tolerance));
    }
}

inline void compare(Vector3Double actual, Vector3Double expected, double tolerance, std::string_view quantity) {
    compare(actual.coordinateX, expected.coordinateX, tolerance, std::format("{} X", quantity));
    compare(actual.coordinateY, expected.coordinateY, tolerance, std::format("{} Y", quantity));
    compare(actual.coordinateZ, expected.coordinateZ, tolerance, std::format("{} Z", quantity));
}

// S01 orders the six lower owners first. Only the lower layer is refined, with new owners appended.
inline std::size_t layerOf(std::size_t owner) {
    return owner >= 6 && owner < 12 ? 1 : 0;
}

struct LayerTotals {
    Vector3Double firstMomentKilogramMeters{};
    Vector3Double momentumKilogramMetersPerSecond{};
    Vector3Double angularMomentumKilogramMetersSquaredPerSecond{};
    double kineticJoules = 0;
    double maximumSpeedMetersPerSecond = 0;
    double internalJoules = 0;
    double volumeCubicMeters = 0;
    std::array<double, 2> kilograms{};
};

using LayerPair = std::array<LayerTotals, 2>;

struct Clearance {
    double lowerMeters = std::numeric_limits<double>::infinity();
    double upperMeters = std::numeric_limits<double>::infinity();
};

Clearance clearance(const world::MatterView& view);
LayerPair measureLayers(const world::MaterialFields& fields);
void checkContactBalance(const world::MatterView& start, const motion::MotionResult& result, double seconds,
                         Vector3Double storageFirstMoment = {}, Vector3Double storageAngularMomentum = {});
void checkClockRounding();
void checkContactCrossings();
void checkBoostContact();
void checkRefinedImpact();
void checkPressureWork();
world::MatterView storeRotatingPair(const std::array<world::MaterialVolume, 2>& volumes,
                                    const std::array<motion::CornerVectors, 2>& velocities, double massKilograms,
                                    std::array<double, 2> internalJoules);
void checkTriangularSupport(const world::MatterView& view, std::string_view name);
void checkSlidingChords();
void checkRotatingContact();
void checkEndpointContacts();
void checkSlidingContact();
void checkTriangularContact();
void checkLayerDynamics();
} // namespace derivean::simulation::test::motionReference::layers
