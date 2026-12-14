#include "AffineBody.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "planet-run/RunExpectations.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "refinement-graph/schema/RefinementFluxBatch.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include <algorithm>
#include <array>
#include <optional>

namespace derivean::engine::test::planetRestart {
namespace {
namespace clock = simulation::time;
using planetChecks::checked;
using world::SpaceBox;
using world::Vector3Double;
using enum world::MaterialFieldQuantity;
constexpr SpaceBox upperBox{{0, 0, 0}, {1, 1, 2}};
constexpr SpaceBox lowerBox{{0, 0, -1}, {1, 1, 0}};
constexpr SpaceBox interfaceBox{{0, 0, 0}, {1, 1, 0}};
constexpr SpaceBox upperRefinementBox{{0, 0, 0.125}, {1, 1, 2}};
constexpr SpaceBox detachedTip{{0.015625, 0.015625, 1.75}, {0.03125, 0.03125, 1.875}};
constexpr SpaceBox lowerRefinementBox{{0, 0, -1}, {1, 1, -0.125}};

world::MaterialPointInput upperTetrahedron(Vector3Double originMeters) {
    return {
        .extent = {{originMeters, addVectors(originMeters, {1, 0, 0}), addVectors(originMeters, {0, 1, 0}),
                    addVectors(originMeters, {0, 0, 2})}},
        .components = {{1, 2}, {2, 1}},
        .internalEnergyJoules = 100,
        .momentumKilogramMetersPerSecond = {},
        .fieldGradients = {{componentMass, 1, {0, 0, 6}}, {internalEnergy, 0, {0, 0, 12}}, {momentumY, 0, {0, 0, 8}}}};
}

void requestSplit(std::vector<refinementControl::RefinementCandidate>& requests, const world::MatterView& matter,
                  const simulation::graph::CalculationContext& context, SpaceBox accuracy, SpaceBox reads,
                  std::string name, double maximumOwnerCubicMeters) {
    const auto volume = checked(world::readAnalyticVolume(matter, accuracy));
    double largest = 0;
    for (const auto& contribution : volume.contributions) {
        largest = std::max(largest, world::materialVolumeCubicMeters(matter->fields->extents.at(contribution.point)));
    }
    require(largest > 0, "mandatory replay refinement lost its material support");
    if (largest <= maximumOwnerCubicMeters) {
        return;
    }
    requests.push_back({
        {std::move(name),
         context.area,
         context.interval,
         {accuracy, reads},
         {"owner volume", "m^3", "restart control", 0, maximumOwnerCubicMeters},
         {refinementControl::ActivitySource::internalEvolution, largest, true, "prescribed local resolution"},
         {refinementControl::RefinementAxis::space, std::nullopt},
         true},
        {1, 0},
        {},
    });
}

refinementControl::RefinementFluxBatch interfaceTransfer(const world::MatterView& matter,
                                                         const simulation::graph::CalculationContext& context,
                                                         TransferControl control, bool reverse) {
    const auto face = world::planetBox(interfaceBox, bodyOriginMeters);
    const auto senderBox = world::planetBox(upperBox, bodyOriginMeters);
    const auto senders = checked(world::readAnalyticVolume(matter, senderBox));
    refinementControl::RefinementFluxBatch batch;
    batch.reads.push_back({context.area, "restart contact traces", face});
    double areaSquareMeters = 0;
    for (const auto& owner : senders.contributions) {
        const auto contacts = checked(world::readMatterContacts(matter, owner.point, face));
        for (const auto& patch : contacts.patches) {
            if (!patch.oppositePoint) {
                continue;
            }
            require(patch.oppositeState.has_value(), "occupied replay contact has no second trace");
            const auto energyDifference = patch.ownerState.internalEnergyJoulesPerCubicMeter -
                                          patch.oppositeState->internalEnergyJoulesPerCubicMeter;
            const double rateJoulesPerSquareMeterSecond = energyDifference / control.energyDensityPerUnitRate;
            batch.fluxes.push_back({owner.point,
                                    *patch.oppositePoint,
                                    context.interval,
                                    context.interval,
                                    {},
                                    rateJoulesPerSquareMeterSecond});
            areaSquareMeters += patch.areaSquareMeters;
        }
    }
    compare(areaSquareMeters, 0.5, "derived facing area in m^2", 1e-14);
    const auto receivers = checked(world::readAnalyticVolume(matter, world::planetBox(lowerBox, bodyOriginMeters)));
    if (receivers.contributions.size() > 1) {
        require(batch.fluxes.size() == 2 && batch.fluxes.front().secondPoint != batch.fluxes.back().secondPoint,
                "refined receiver must generate two distinct contact proposals");
    }
    if (reverse) {
        std::ranges::reverse(batch.fluxes);
    }
    return batch;
}
} // namespace

AffineStore::Sample startAffineBody() {
    // The touching tetrahedra use the geometry of S09e's second-half repair control.
    const std::array pieces{
        upperTetrahedron(bodyOriginMeters),
        world::MaterialPointInput{{{bodyOriginMeters, addVectors(bodyOriginMeters, {0, 1, 0}),
                                    addVectors(bodyOriginMeters, {1, 0, 0}), addVectors(bodyOriginMeters, {0, 0, -1})}},
                                  {{1, 1}, {2, 1}},
                                  40,
                                  {},
                                  {}},
        upperTetrahedron(detachedOriginMeters),
    };
    return {checked(world::makeMatterView(pieces, 1, affineLayout)),
            clock::enterDayTime(clock::deepTimeBoundary(16, 16).value()).value(),
            {transferScale}};
}

refinementControl::RefinementInputs affineInputs(bool nextInterval, bool reverse, TransferControl control) {
    const auto requests = [=](const auto& matter, const auto& context) {
        std::vector<refinementControl::RefinementCandidate> requested;
        if (nextInterval) {
            requestSplit(requested, matter, context, world::planetBox(lowerRefinementBox, bodyOriginMeters),
                         world::planetBox(lowerBox, bodyOriginMeters), "receiver-after-restore", 0.125);
            requestSplit(requested, matter, context, world::planetBox(detachedTip, detachedOriginMeters),
                         world::planetBox(upperBox, detachedOriginMeters), "detached-tip-after-restore", 0.125);
            if (matter->fields->extents.size() == 5) {
                require(requested.size() == 2, "resume requires two independent initial refinement proposals");
            }
        } else {
            for (const auto originMeters : {bodyOriginMeters, detachedOriginMeters}) {
                requestSplit(requested, matter, context, world::planetBox(upperRefinementBox, originMeters),
                             world::planetBox(upperBox, originMeters),
                             originMeters == bodyOriginMeters ? "near-before-save" : "far-before-save", 0.25);
            }
        }
        if (reverse) {
            std::ranges::reverse(requested);
        }
        return requested;
    };
    refinementControl::RefinementInputs inputs{requests, {}};
    if (nextInterval) {
        inputs.flux = [=](const auto& matter, const auto& context) {
            return interfaceTransfer(matter, context, control, reverse);
        };
    }
    return inputs;
}
} // namespace derivean::engine::test::planetRestart
