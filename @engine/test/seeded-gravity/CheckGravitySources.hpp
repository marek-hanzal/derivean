#pragma once
#include "calculation-acceptance/Expect.hpp"
#include "seeded-planet/fn/VerifyGravity.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <array>
#include <span>

namespace derivean::engine::test {
inline void checkGravitySources() {
    using seededPlanet::verifyGravitySources;
    using simulation::thermodynamics::forsteriteComponent;
    using simulation::thermodynamics::ironComponent;
    const auto field = [](std::span<const world::MaterialPointInput> points) {
        auto fields = world::assembleMaterialFields(points, 7);
        if (!fields) {
            throw std::runtime_error(fields.error());
        }
        auto assembled = simulation::gravity::assembleGravityField(*fields);
        if (!assembled) {
            throw std::runtime_error(assembled.error());
        }
        return *assembled;
    };
    const world::MaterialVolume tetrahedron{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}};
    const world::MaterialPointInput point{tetrahedron, {{ironComponent, 2}, {forsteriteComponent, 6}}, 100, {}};
    std::array points{point, point};
    for (auto& vertex : points.back().extent.cornersMeters) {
        vertex.coordinateX += 2;
    }
    const auto source = field(points);
    points.back().components = {{ironComponent, 3}, {forsteriteComponent, 5}};
    points.back().internalEnergyJoules = 110;
    const auto candidate = field(points);
    require(candidate->fields != source->fields && verifyGravitySources(*source, *candidate).has_value(),
            "S08 rejected identical S05 inputs owned by distinct mixtures");

    const auto reject = [&](std::span<const world::MaterialPointInput> changed, std::string_view expected) {
        const auto result = verifyGravitySources(*source, *field(changed));
        require(!result && result.error().contains(expected),
                std::format("S08 expected S05 rejection for {}", expected));
    };
    reject(std::span(points).first(1), "volumes");
    auto changed = points;
    changed.back().components.back().kilograms = 5.25;
    reject(changed, "mass changed at point 1");
    changed = points;
    auto& corners = changed.back().extent.cornersMeters;
    corners.back().coordinateZ = std::nextafter(1., 2.);
    reject(changed, "point 1 corner 3");
    corners.back().coordinateZ = 1.;
    corners.back().coordinateY = -0.;
    reject(changed, "point 1 corner 3");
    std::ranges::swap(points.front(), points.back());
    reject(points, "point 0 corner 0");
}
} // namespace derivean::engine::test
