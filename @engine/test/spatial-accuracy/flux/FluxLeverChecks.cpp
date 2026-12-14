#include "FluxLeverChecks.hpp"

#include "FluxFixture.hpp"
#include "FluxSettlementChecks.hpp"
#include "interval/fn/Intervals.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-contact/schema/MatterContactPatch.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-flux/fn/ResolveRefinementFluxes.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

namespace derivean::engine::test::spatialAccuracy::flux {
namespace {
using namespace fixtures;
using world::Vector3Double;

void checkLeverAt(double coordinateXMeters, double widthMeters) {
    const Vector3Double center{coordinateXMeters, 1, 0};
    const auto body = [&](double heightMeters) -> world::MaterialPointInput {
        const world::MaterialVolume extent{{Vector3Double{coordinateXMeters, 0, 0},
                                            {coordinateXMeters + widthMeters, 0, 0},
                                            {coordinateXMeters, 3, 0},
                                            {coordinateXMeters, 1, heightMeters}}};
        return {extent,
                {{firstComponent, firstStockKilograms}, {secondComponent, secondStockKilograms}},
                internalStockJoules,
                {0, 0, 2 * (firstStockKilograms + secondStockKilograms)}};
    };
    const world::SpaceBox whole{{coordinateXMeters - 1, -1, -2}, {coordinateXMeters + 1, 4, 2}};
    const std::array bodies{body(-1), body(1)};
    const auto before = checked(world::makeMatterView(bodies, 18, {whole, 1, 250}), "commit a thin contact lever");
    const auto contact = checked(world::readMatterContacts(before, coarsePoint, whole), "read the thin contact lever");
    const auto shared =
        std::ranges::find(contact.patches, finePoints.front(), &world::MatterContactPatch::oppositePoint);
    require(shared != contact.patches.end(), "thin contact has no positive-area shared face");
    compare(shared->areaSquareMeters, 1.5 * widthMeters, 0, "thin contact area (m^2)");
    if (coordinateXMeters != 0) {
        compare(shared->positionMeters.coordinateX, coordinateXMeters, 0, "rounded absolute face centroid X (m)");
    }

    const auto root = simulation::interval::rootInterval(557);
    const simulation::time::PhysicalInterval physical{17, 4};
    const double scale = 1 / widthMeters;
    const std::array proposals{simulation::transfer::RefinementFlux{
        coarsePoint, finePoints.front(), root, root, {{firstComponent, scale}}, 0, 2 * scale, {0, 0, 2 * scale}}};
    const auto replacement = checked(simulation::transfer::resolveRefinementFluxes(before, root, physical, proposals),
                                     "resolve the thin contact's nonzero local lever");
    const auto after = applyFluxReplacements(before, replacement);
    require(replacement.size() == bodies.size(), "thin contact exchange must update both bodies");

    const std::array regions{world::SpaceBox{whole.lowerMeters, {whole.upperMeters.coordinateX, 4, 0}},
                             world::SpaceBox{{whole.lowerMeters.coordinateX, -1, 0}, whole.upperMeters}};
    for (std::size_t side = 0; side < regions.size(); ++side) {
        const auto initial =
            checked(world::readVolume(before, regions[side], center), "read original thin-contact moment");
        const auto final = checked(world::readVolume(after, regions[side], center), "read final thin-contact moment");
        require(initial.angularMomentum && final.angularMomentum, "thin contact must retain angular measurements");
        const double signedDirection = side == 0 ? 1 : -1;
        // Area is 3W/2, duration is 4 s, impulse magnitude is 12 kg m/s, and the exact X arm is W/3.
        const double expected = signedDirection * 4 * widthMeters;
        const double actual = final.angularMomentum->kilogramMetersSquaredPerSecond.coordinateY -
                              initial.angularMomentum->kilogramMetersSquaredPerSecond.coordinateY;
        compare(actual, expected, 4096 * std::numeric_limits<double>::epsilon() * std::abs(expected),
                "angular change using the small X arm (kg m^2/s)");
    }
}
} // namespace

void checkFluxLever() {
    constexpr double planetXMeters = 6'371'000.5;
    const double widthMeters = std::nextafter(planetXMeters, std::numeric_limits<double>::infinity()) - planetXMeters;
    checkLeverAt(0, widthMeters);
    checkLeverAt(planetXMeters, widthMeters);
}
} // namespace derivean::engine::test::spatialAccuracy::flux
