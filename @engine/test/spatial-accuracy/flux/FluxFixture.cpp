#include "FluxFixture.hpp"

#include "interval/fn/Intervals.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-contact/schema/MatterContactPatch.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <utility>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::flux {
namespace {
using namespace fixtures;
namespace interval = simulation::interval;
using simulation::transfer::RefinementFlux;
using world::Vector3Double;

constexpr Vector3Double sharedCorner{2, -1, 0};
constexpr std::array diagonalCorners{Vector3Double{6, -1, 0}, Vector3Double{5, 0, 0}, Vector3Double{3, 2, 0},
                                     Vector3Double{2, 3, 0}};
constexpr auto interfaceCenterMeters = Vector3Double{3, 1, 0};
constexpr double coarseReachMeters = 3;
constexpr double fineReachMeters = 4;

world::SpaceBox searchBox(double reachMeters) {
    const Vector3Double extent{reachMeters, reachMeters, reachMeters};
    return {world::subtractVectors(interfaceCenterMeters, extent), world::addVectors(interfaceCenterMeters, extent)};
}

world::MaterialPointInput makeBody(Vector3Double first, Vector3Double second, double baseZMeters, double heightMeters,
                                   Vector3Double translationMeters) {
    auto corner = sharedCorner;
    corner.coordinateZ = first.coordinateZ = second.coordinateZ = baseZMeters;
    // The apex projection is the face centroid. Translating mass in Z then keeps every body's angular balance.
    const Vector3Double apex{(corner.coordinateX + first.coordinateX + second.coordinateX) / 3,
                             (corner.coordinateY + first.coordinateY + second.coordinateY) / 3,
                             baseZMeters + heightMeters};
    const auto momentum =
        world::scaleVector(transportVelocityMetersPerSecond, firstStockKilograms + secondStockKilograms);
    return {{{world::addVectors(corner, translationMeters), world::addVectors(first, translationMeters),
              world::addVectors(second, translationMeters), world::addVectors(apex, translationMeters)}},
            {{firstComponent, firstStockKilograms}, {secondComponent, secondStockKilograms}},
            internalStockJoules,
            momentum,
            {{world::MaterialFieldQuantity::internalEnergy, 0, {0, 0, 1}}}};
}

template <std::size_t count>
void appendIntervals(std::vector<RefinementFlux>& proposals, const interval::Interval& root, std::uint32_t finePoint,
                     const std::array<unsigned, count>& ends, const std::array<double, count>& relativeRates,
                     double direction) {
    unsigned begin = 0;
    for (std::size_t index = 0; index < count; ++index) {
        const auto frame = interval::subinterval(root, {begin, 4}, {ends[index], 4});
        require(frame.has_value(), "construct the test's fine time frame");
        const auto rate = direction * relativeRates[index];
        proposals.push_back({coarsePoint,
                             finePoint,
                             root,
                             *frame,
                             {{firstComponent, rate}, {secondComponent, 0.5 * rate}},
                             8 * rate,
                             3 * rate,
                             {0, 0, 3 * rate}});
        begin = ends[index];
    }
}
} // namespace

world::MatterView makeFluxFixture(double positiveGapMeters, Vector3Double translationMeters) {
    const std::array inputs{makeBody(diagonalCorners.front(), diagonalCorners.back(), 0, -2, translationMeters),
                            makeBody(diagonalCorners[0], diagonalCorners[1], positiveGapMeters, 1, translationMeters),
                            makeBody(diagonalCorners[1], diagonalCorners[2], positiveGapMeters, 1.5, translationMeters),
                            makeBody(diagonalCorners[2], diagonalCorners[3], positiveGapMeters, 2, translationMeters)};
    return checked(world::makeMatterView(inputs, 41, {world::planetBox(wholeFixture, translationMeters), 1, 500}),
                   "commit mixed-resolution bodies");
}

void checkFluxContacts(const world::MatterView& view, double positiveGapMeters, Vector3Double translationMeters) {
    const auto coarse = checked(
        world::readMatterContacts(view, coarsePoint, world::planetBox(searchBox(coarseReachMeters), translationMeters)),
        "search from the coarse side (3 m)");
    const auto countShared = [](const auto& patches) {
        return std::ranges::count_if(patches, [](const auto& patch) {
            return patch.oppositePoint.has_value();
        });
    };
    const bool joined = positiveGapMeters == 0;
    require(countShared(coarse.patches) == (joined ? 3 : 0), "coarse contact count with 3 m reach");
    constexpr std::array areasSquareMeters{2.0, 4.0, 2.0};
    for (std::size_t index = 0; index < finePoints.size(); ++index) {
        const auto fine =
            checked(world::readMatterContacts(view, finePoints[index],
                                              world::planetBox(searchBox(fineReachMeters), translationMeters)),
                    "search from a fine side (4 m)");
        require(countShared(fine.patches) == (joined ? 1 : 0), "fine contact count with 4 m reach");
        const auto patch = std::ranges::find_if(fine.patches, [](const auto& surface) {
            return surface.outwardUnitNormal == Vector3Double{0, 0, -1};
        });
        require(patch != fine.patches.end(), "fine interface was lost");
        compare(patch->areaSquareMeters, areasSquareMeters[index], 0, "fine interface area (m^2)");
        compare(patch->positionMeters.coordinateZ, translationMeters.coordinateZ + positiveGapMeters, 0,
                "fine face elevation (m)");
        if (joined) {
            const auto opposite =
                std::ranges::find(coarse.patches, finePoints[index], &world::MatterContactPatch::oppositePoint);
            require(patch->oppositePoint == coarsePoint && opposite != coarse.patches.end(),
                    "missing reciprocal coarse-fine contact");
            compare(opposite->areaSquareMeters, areasSquareMeters[index], 0, "coarse patch area (m^2)");
            require(opposite->positionMeters == patch->positionMeters,
                    "opposed reach changed the common contact center");
        }
    }
}

std::vector<RefinementFlux> prescribedFluxes(const interval::Interval& root, double direction) {
    std::vector<RefinementFlux> proposals;
    appendIntervals(proposals, root, finePoints[0], std::array{2U, 4U}, std::array{0.5, 1.5}, direction);
    appendIntervals(proposals, root, finePoints[1], std::array{1U, 2U, 4U}, std::array{0.5, 1.5, 1.0}, direction);
    appendIntervals(proposals, root, finePoints[2], std::array{1U, 2U, 3U, 4U}, std::array{1.5, 0.5, 1.25, 0.75},
                    direction);
    return proposals;
}

void reverseFluxRepresentation(RefinementFlux& proposal) {
    std::swap(proposal.firstPoint, proposal.secondPoint);
    std::swap(proposal.firstInterval, proposal.secondInterval);
    for (auto& component : proposal.components) {
        component.kilogramsPerSquareMeterSecond *= -1;
    }
    proposal.internalEnergyJoulesPerSquareMeterSecond *= -1;
    proposal.kineticEnergyJoulesPerSquareMeterSecond *= -1;
    proposal.momentumKilogramMetersPerSecondPerSquareMeterSecond =
        world::scaleVector(proposal.momentumKilogramMetersPerSecondPerSquareMeterSecond, -1);
}
} // namespace derivean::engine::test::spatialAccuracy::flux
