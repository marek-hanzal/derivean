#include "AdaptiveMatter.hpp"

#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-field/schema/MaterialFieldGradientRange.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "spatial-index/schema/SpatialLayout.hpp"
#include <algorithm>
#include <bit>
#include <cstdint>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::adaptive {
namespace {
using fixtures::checked;
using fixtures::compare;
using fixtures::require;

constexpr world::SpatialLayout layout{{{63, -33, 15}, {70, -30, 18}}, 0.5, 8192};
constexpr std::uint64_t initialRevision = 1;

// One hundred joules per initial tetrahedron with a fixed affine variation on the first occupied metre.
constexpr world::MaterialFieldGradient energyGradient{world::MaterialFieldQuantity::internalEnergy, 0, {12, 0, 0}};

bool sameFloatingPointBits(double first, double second) {
    return std::bit_cast<std::uint64_t>(first) == std::bit_cast<std::uint64_t>(second);
}

bool sameVectorBits(world::Vector3Double first, world::Vector3Double second) {
    return sameFloatingPointBits(first.coordinateX, second.coordinateX) &&
           sameFloatingPointBits(first.coordinateY, second.coordinateY) &&
           sameFloatingPointBits(first.coordinateZ, second.coordinateZ);
}
} // namespace

world::SpaceBox laneBox(double firstMeters, double lastMeters) {
    return world::planetBox({{firstMeters, 0, 0}, {lastMeters, 1, 1}}, laneOriginMeters);
}

world::MatterView makeLane() {
    std::vector<world::MaterialPointInput> points;
    const auto appendMetre = [&](double startMeters) {
        fixtures::appendBox(points, laneBox(startMeters, startMeters + 1), [&](const world::MaterialVolume& extent) {
            world::MaterialPointInput point{extent, {{firstComponent, 1}, {secondComponent, 2}}, 100, {}};
            if (startMeters == 0) {
                point.fieldGradients.push_back(energyGradient);
            }
            return point;
        });
    };
    appendMetre(0);
    appendMetre(1);
    appendMetre(2);
    appendMetre(detachedStartMeters);
    return checked(world::makeMatterView(points, initialRevision, layout), "assemble adaptive lane");
}

void compareLaneInventory(const world::MatterView& matter) {
    const auto total = checked(world::readAnalyticVolume(matter, laneBox(0, laneEndMeters)), "integrate adaptive lane");
    const auto gap =
        checked(world::readAnalyticVolume(matter, laneBox(corridorEndMeters, detachedStartMeters)), "integrate gap");
    // All coordinates and per-owner inventories are binary-exact. The tolerances cover sums of rounded child
    // integrals on this 24-tetrahedron control and are far below any one original owner's inventory.
    compare(total.occupiedCubicMeters, 4, 1e-12, "adaptive lane occupied volume in m³");
    compare(gap.occupiedCubicMeters, 0, 0, "adaptive lane open gap volume occupied in m³");
    require(total.components.size() == 2 && total.components[0].component == firstComponent &&
                total.components[1].component == secondComponent,
            "adaptive lane lost constituent identity");
    compare(total.components[0].kilograms, 24, 1e-11, "adaptive lane first constituent in kg");
    compare(total.components[1].kilograms, 48, 1e-11, "adaptive lane second constituent in kg");
    compare(total.internalEnergyJoules, 2400, 1e-10, "adaptive lane internal energy in J");
    require(total.momentumKilogramMetersPerSecond == world::Vector3Double{},
            "adaptive lane gained linear momentum in kg·m/s");
}

void compareMatterBits(const world::MatterView& actual, const world::MatterView& expected) {
    const auto& first = *actual->fields;
    const auto& second = *expected->fields;
    require(first.revision == second.revision, "adaptive replay committed a different matter revision");
    require(first.componentOffsets == second.componentOffsets &&
                std::ranges::equal(first.components, second.components,
                                   [](const auto& left, const auto& right) {
                                       return left.component == right.component &&
                                              sameFloatingPointBits(left.kilograms, right.kilograms);
                                   }),
            "adaptive replay changed the component inventory bits");
    require(std::ranges::equal(first.extents, second.extents,
                               [](const world::MaterialVolume& left, const world::MaterialVolume& right) {
                                   return std::ranges::equal(left.cornersMeters, right.cornersMeters, sameVectorBits);
                               }),
            "adaptive replay changed the extent bits or owner order");
    require(std::ranges::equal(first.internalEnergyJoules, second.internalEnergyJoules, sameFloatingPointBits) &&
                std::ranges::equal(first.momentumKilogramMetersPerSecond, second.momentumKilogramMetersPerSecond,
                                   sameVectorBits),
            "adaptive replay changed the energy or momentum bits");
    require(
        std::ranges::equal(
            first.fieldGradientRanges, second.fieldGradientRanges,
            [](const world::MaterialFieldGradientRange& left, const world::MaterialFieldGradientRange& right) {
                return left.point == right.point && left.offset == right.offset && left.count == right.count;
            }) &&
            std::ranges::equal(first.fieldGradients, second.fieldGradients,
                               [](const world::MaterialFieldGradient& left, const world::MaterialFieldGradient& right) {
                                   return left.quantity == right.quantity && left.component == right.component &&
                                          sameVectorBits(left.derivativePerMeter, right.derivativePerMeter);
                               }),
        "adaptive replay changed affine field bits or ownership");
    require(actual->entries == expected->entries, "adaptive replay changed the spatial index");
}
} // namespace derivean::engine::test::spatialAccuracy::adaptive
