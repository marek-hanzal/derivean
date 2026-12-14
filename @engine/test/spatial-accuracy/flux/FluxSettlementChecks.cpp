#include "FluxSettlementChecks.hpp"

#include "FluxFixture.hpp"
#include "FluxLeverChecks.hpp"
#include "FluxReference.hpp"
#include "interval/fn/Intervals.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-flux/fn/ResolveRefinementFluxes.hpp"
#include "refinement-flux/schema/RefinementFluxPoint.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::flux {
namespace {
using namespace fixtures;
namespace interval = simulation::interval;
namespace transfer = simulation::transfer;
constexpr world::Vector3Double planetTranslationMeters{6'371'000.5, 1'250'000.125, -2'331'000.5};

} // namespace

world::MatterView applyFluxReplacements(const world::MatterView& view,
                                        std::span<const transfer::RefinementFluxPoint> replacements) {
    const auto& base = *view->fields;
    std::vector<world::MaterialPointInput> points;
    for (std::uint32_t point = 0; point < base.extents.size(); ++point) {
        const auto components = world::pointComponents(base, point);
        const auto gradients = world::pointFieldGradients(base, point);
        points.push_back({base.extents[point],
                          {components.begin(), components.end()},
                          base.internalEnergyJoules[point],
                          base.momentumKilogramMetersPerSecond[point],
                          {gradients.begin(), gradients.end()}});
    }
    const auto orderedPoints =
        std::ranges::is_sorted(replacements, {}, &transfer::RefinementFluxPoint::point) &&
        std::ranges::adjacent_find(replacements, {}, &transfer::RefinementFluxPoint::point) == replacements.end();
    require(orderedPoints, "settlement must return one replacement per point in point order");
    for (const auto& replacement : replacements) {
        points.at(replacement.point) = replacement.material;
    }
    return checked(world::makeMatterView(points, base.revision + 1, view->layout),
                   "commit independent settlement check");
}

namespace {
void checkUnequalOverlap(const world::MatterView& view, const interval::Interval& root,
                         const simulation::time::PhysicalInterval& sample) {
    const auto middle = interval::subinterval(root, {1, 4}, {3, 4});
    const auto early = interval::subinterval(root, {0, 1}, {1, 2});
    const auto last = interval::subinterval(root, {3, 4}, {1, 1});
    require(middle && early && last, "create partially overlapping heat proposals");
    const std::array proposals{transfer::RefinementFlux{coarsePoint, finePoints[0], *middle, *early, {}, 10},
                               transfer::RefinementFlux{coarsePoint, finePoints[0], *middle, *last, {}, 1000}};
    const auto replacements = checked(transfer::resolveRefinementFluxes(view, root, sample, proposals),
                                      "integrate partly and barely touching time ranges");
    const auto after = applyFluxReplacements(view, replacements);
    const auto& fields = *after->fields;
    // [1, 3] intersects [0, 2] for one second and meets [3, 4] only at an endpoint.
    compare(fields.internalEnergyJoules.at(coarsePoint), internalStockJoules - 20, 0, "coarse heat (J)");
    compare(fields.internalEnergyJoules.at(finePoints[0]), internalStockJoules + 20, 0, "fine heat (J)");
    require(replacements.size() == 2, "partial time overlap must change only the two contact owners");
}

void checkSettlementInFrame(world::Vector3Double translationMeters) {
    const auto view = makeFluxFixture(0, translationMeters);
    checkFluxContacts(view, 0, translationMeters);
    const auto root = interval::rootInterval(551);
    const simulation::time::PhysicalInterval sample{13, 4};
    for (const double direction : {1.0, -1.0}) {
        auto proposals = prescribedFluxes(root, direction);
        const auto accepted = checked(transfer::resolveRefinementFluxes(view, root, sample, proposals), "mixed flux");
        const auto after = applyFluxReplacements(view, accepted);
        checkFluxState(view, after, direction > 0 ? wholeWeightsSquareMeterSeconds : reverseWeightsSquareMeterSeconds,
                       translationMeters);

        std::ranges::reverse(proposals);
        for (auto& proposal : proposals) {
            reverseFluxRepresentation(proposal);
        }
        const auto reordered = checked(transfer::resolveRefinementFluxes(view, root, sample, proposals),
                                       "mixed flux in reversed order and representation");
        requireSameFluxMatter(after, applyFluxReplacements(view, reordered));

        proposals.push_back(proposals.front());
        reverseFluxRepresentation(proposals.back());
        const auto repeated = transfer::resolveRefinementFluxes(view, root, sample, proposals);
        require(!repeated && repeated.error().find("overlapping refinement flux proposals") != std::string::npos,
                "duplicate space-time transfer was accepted");
        proposals.pop_back();
        const auto retried =
            checked(transfer::resolveRefinementFluxes(view, root, sample, proposals), "retry mixed flux");
        requireSameFluxMatter(after, applyFluxReplacements(view, retried));
    }
    checkUnequalOverlap(view, root, sample);

    const auto separated = makeFluxFixture(gapMeters, translationMeters);
    checkFluxContacts(separated, gapMeters, translationMeters);
    const auto ignored = checked(transfer::resolveRefinementFluxes(separated, root, sample, prescribedFluxes(root, 1)),
                                 "apply the same proposals to physically separated owners");
    require(ignored.empty(), "a proposed flux crossed a positive vacuum gap");
}
} // namespace

void checkFluxSettlements() {
    checkSettlementInFrame({});
    checkSettlementInFrame(planetTranslationMeters);
    checkFluxLever();
}
} // namespace derivean::engine::test::spatialAccuracy::flux
