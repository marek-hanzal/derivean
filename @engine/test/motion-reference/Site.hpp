#pragma once
#include "calculation-acceptance/Expect.hpp"
#include "initial-mixing-regions/schema/Settings.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <print>

namespace derivean::engine::test::motionReference {
using world::Vector3Double;

// First interior Cartesian probe of S09f, fixed before examining either seed or integrating motion.
inline constexpr Vector3Double positionMeters{-2'496'000, 1'872'000, 2'340'000};
inline constexpr std::uint64_t intervalCount = 14'415'511'680'000'000;
inline constexpr unsigned shellCount = 4;
inline constexpr double amplitude = simulation::initialMixing::Settings{42}.amplitude;

inline double massKilograms(const world::MaterialFields& fields, std::size_t point) {
    return world::componentMassKilograms(world::pointComponents(fields, point));
}

inline std::string coordinates(Vector3Double vector) {
    return std::format("({:.13g},{:.13g},{:.13g})", vector.coordinateX, vector.coordinateY, vector.coordinateZ);
}

inline Vector3Double tangent(Vector3Double vector) {
    return projectOntoTangentPlane(vector, normalizeVector(positionMeters));
}

inline void reportVector(std::string_view name, Vector3Double vector) {
    const auto normal = normalizeVector(positionMeters);
    const auto east = normalizeVector(computeCrossProduct({0, 0, 1}, normal));
    const auto north = computeCrossProduct(normal, east);
    std::println("{} xyz={} norm={:.13g} radial={:.13g} east={:.13g} north={:.13g}", name, coordinates(vector),
                 computeVectorLength(vector), computeDotProduct(vector, normal), computeDotProduct(vector, east),
                 computeDotProduct(vector, north));
}
} // namespace derivean::engine::test::motionReference
