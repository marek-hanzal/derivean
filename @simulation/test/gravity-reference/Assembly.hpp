#pragma once

#include "matter/fn/CommitMatter.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <array>
#include <stdexcept>

namespace derivean::simulation::test::gravityReference {

using world::Vector3Double;

// Integer multiples of nine allow a non-axis-aligned rotation with exactly representable corners.
inline constexpr std::array<Vector3Double, 8> probesMeters{{
    {18, 18, 18},      // First centroid
    {99, 15.75, 4.5},  // Second centroid
    {18, 9, 27},       // Open face
    {0, 18, 18},       // Open edge
    {0, 0, 0},         // Vertex
    {54, 18, 0},       // Gap
    {-108, 108, -126}, // Outside
    {13500, -9000, 4500},
}};

enum class Placement { original, oblique, translated, reordered };

inline Vector3Double place(Vector3Double positionMeters, Placement placement) {
    if (placement == Placement::translated) {
        return addVectors(positionMeters, {6371000, -3200000, 1800000});
    }
    if (placement == Placement::oblique) {
        const auto [first, second, third] = positionMeters;
        return {(first + 8 * second + 4 * third) / 9, (8 * first + second - 4 * third) / 9,
                (-4 * first + 4 * second - 7 * third) / 9};
    }
    return positionMeters;
}

inline Vector3Double originalDirection(Vector3Double vector, Placement placement) {
    if (placement != Placement::oblique) {
        return vector;
    }
    const auto [first, second, third] = vector;
    return {(first + 8 * second - 4 * third) / 9, (8 * first + second + 4 * third) / 9,
            (4 * first - 4 * second - 7 * third) / 9};
}

inline world::MatterView assemble(Placement placement, double secondTiltRadians = 0) {
    std::array<world::MaterialPointInput, 3> points{{
        {{{{{0, 0, 0}, {0, 36, 36}, {36, 0, 36}, {36, 36, 0}}}}, {{2, 96000000}, {1, 32000000}}, 0, {}},
        {{{{{81, 0, -9}, {126, 9, -18}, {90, 45, 9}, {99, 9, 36}}}}, {{1, 80000000}}, 0, {}},
        {{{{{-45, 27, 54}, {-90, 36, 63}, {-63, -9, 54}, {-54, 18, 90}}}}, {{2, 48000000}}, 0, {}},
    }};
    // Optional virtual work check. Only body 1 turns, about the positive Y axis through its own centroid.
    if (secondTiltRadians != 0) {
        const double cosine = std::cos(secondTiltRadians);
        const double sine = std::sin(secondTiltRadians);
        const auto pivot = probesMeters[1];
        for (auto& corner : points[1].extent.cornersMeters) {
            const auto [first, second, third] = subtractVectors(corner, pivot);
            corner = addVectors(pivot, {first * cosine + third * sine, second, third * cosine - first * sine});
        }
    }
    for (auto& point : points) {
        for (auto& corner : point.extent.cornersMeters) {
            corner = place(corner, placement);
        }
    }
    if (placement == Placement::reordered) {
        std::swap(points.front(), points.back());
    }
    world::MatterView matter;
    const auto origin = place({}, placement);
    const world::SpatialLayout layout{
        {addVectors(origin, {-180, -180, -180}), addVectors(origin, {180, 180, 180})}, 36, 4096};
    const auto committed = commitMatter(matter, points, layout);
    if (!committed) {
        throw std::runtime_error(committed.error());
    }
    return matter;
}

} // namespace derivean::simulation::test::gravityReference
