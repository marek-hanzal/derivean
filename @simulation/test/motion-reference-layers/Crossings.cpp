#include "LayerChecks.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "moving-contact/fn/ContactLocation.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include <algorithm>

namespace derivean::simulation::test::motionReference::layers {
namespace {
constexpr double spacing = 0x1p-53;

auto checkCrossing(const world::MaterialVolume& initial, const world::MaterialVolume& final, double riseMeters,
                   const world::ContactPolygon& support, Vector3Double center) {
    constexpr world::MaterialVolume lower{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}}}};
    require(world::moving::preservesOrientation(initial, final), "singular crossing fixture");
    world::moving::CornerPaths paths;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        paths[corner].fill(lower.cornersMeters[corner]);
        paths[corner + 4] = {initial.cornersMeters[corner], final.cornersMeters[corner]};
    }
    const auto event = checked(world::moving::sweptContact(paths, false), "sweep tilted triangle");
    require(event.has_value(), "missed a tilted triangle crossing");
    // The first closing height is 1 - (2 - rise) s metres. Its root lies between adjacent binary64 times.
    const boost::multiprecision::cpp_rational expected = 1 / (2 - world::rationalCoordinate(riseMeters));
    compare(event->timeFraction, 0.5, 0, "lower crossing fraction");
    require(event->sampleFraction == expected,
            std::format("crossing fraction {}, expected {}", event->sampleFraction.str(), expected.str()));
    require(event->secondOffsetMeters == world::ExactPosition{} &&
                std::ranges::is_permutation(event->polygonMeters, support),
            "contact includes a corner outside the first support plane");
    compare(world::roundExactPosition(event->positionMeters), center, 0, "first support centroid (m)");
    return world::moving::projectedContactSites(paths, *event);
}
} // namespace

void checkContactCrossings() {
    world::MaterialVolume upper{{{{0.125, 0.125, 1}, {0.5, 0.125, 1}, {0.125, 0.5, 1.25}, {0.125, 0.125, 2}}}};
    auto target = upper;
    target.cornersMeters[0].coordinateZ = -1 + spacing;
    target.cornersMeters[1].coordinateZ = -1 + 3 * spacing;
    constexpr Vector3Double first{0.125, 0.125, 0};
    const auto point = world::exactPlanePosition(first);
    const auto sites = checkCrossing(upper, target, spacing, {point}, first);
    // The second corner still has a gap of 2 / (2^54 - 1) m. Each site must stay on its own surface.
    const auto foot = world::exactPlanePosition({0.5, 0.125, 0});
    auto raised = foot;
    raised[2] = boost::multiprecision::cpp_rational{2, world::powerOfTwo(54) - 1};
    require(std::ranges::contains(sites, std::pair{point, point}) &&
                std::ranges::contains(sites, std::pair{foot, raised}),
            "projected sites lost the distinct gap at the second corner");
    std::swap(upper.cornersMeters[0], upper.cornersMeters[1]);
    std::swap(target.cornersMeters[0], target.cornersMeters[1]);
    checkCrossing(upper, target, spacing, {point}, first);
    target.cornersMeters[0].coordinateZ = -1 + spacing;
    checkCrossing(upper, target, spacing, {point, foot}, {0.3125, 0.125, 0});

    // The origin persists. Corner 1 leaves the plane at 1/2, just before corner 2 closes the edge.
    upper = {{{{0, 0, 0}, {-0.5, 0.5, -spacing / 2}, {0.5, 0, 1}, {0, 0, 2}}}};
    target = upper;
    target.cornersMeters[1] = {0.5, 0.5, spacing / 2};
    target.cornersMeters[2].coordinateZ = -1 + 2 * spacing;
    checkCrossing(upper, target, 2 * spacing, {{}, world::exactPlanePosition({0.5, 0, 0})}, {0.25, 0, 0});
}
} // namespace derivean::simulation::test::motionReference::layers
