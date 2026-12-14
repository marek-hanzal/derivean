#include "MechanicsPressureLaw.hpp"

#include "calculation-graph/schema/CalculationContext.hpp"
#include "interaction-execution/fn/MakeInteractionFluxLaw.hpp"
#include "interaction-neighborhood/schema/InteractionCandidate.hpp"
#include "interaction-neighborhood/schema/InteractionCandidateUse.hpp"
#include "interaction-neighborhood/schema/InteractionNeighborhood.hpp"
#include "interaction-neighborhood/schema/InteractionNeighborhoodQuery.hpp"
#include "interval/fn/Intervals.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "matter-contact/schema/MatterContactPatch.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "refinement-flux/schema/RefinementContactSelection.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "refinement-graph/schema/RefinementFluxBatch.hpp"
#include "refinement-request/schema/RefinementChange.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "spatial-accuracy/remap/RotationReference.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace derivean::engine::test::interaction {
namespace {
using namespace spatialAccuracy::fixtures;
using world::Vector3Double;
namespace graph = simulation::graph;
namespace interval = simulation::interval;
namespace refinement = simulation::refinement;
namespace transfer = simulation::transfer;
namespace time = simulation::time;
namespace interactionEngine = derivean::engine::interaction;
using CandidateUse = simulation::InteractionCandidateUse;

world::SpaceBox pressureFace(double height) {
    return {{2, 1, height}, {4, 2, height}};
}

std::vector<simulation::InteractionNeighborhoodQuery> pressureQueries(const PressureFixture& fixture,
                                                                      const PressureRun& run,
                                                                      const world::MatterView& view) {
    std::vector<simulation::InteractionNeighborhoodQuery> queries;
    for (std::uint32_t owner = 0; owner < fixture.bodies.size(); ++owner) {
        if (owner > 0 && run.unilateralSearch) {
            // Its smaller sphere stays strictly above the interface, even though the lower search finds this owner.
            const auto center = spatialAccuracy::remap::centroid(view->fields->extents.at(owner));
            queries.push_back({owner, center, 1.0 / 16, {center, center}});
        } else {
            const double height = fixture.bodies[owner].faceCentroidMeters.coordinateZ;
            queries.push_back({owner, {3, 1.5, height}, 2, pressureFace(height)});
        }
    }
    if (run.reverseProposal) {
        std::ranges::reverse(queries);
        // Repeat the lower owner's active contact query after reversing the order.
        const auto repeatedQuery = queries.back();
        queries.push_back(repeatedQuery);
    }
    return queries;
}

void collectPressureContacts(const PressureFixture& fixture, const PressureRun& run, const world::MatterView& view,
                             const graph::CalculationContext& context,
                             std::span<const simulation::InteractionNeighborhood> neighborhoods,
                             refinement::RefinementFluxBatch& batch) {
    require(neighborhoods.size() == fixture.bodies.size(), "pressure search repeated or omitted an owner query");
    const bool touching = fixture.gapMeters == 0;
    std::vector<std::size_t> observations(fixture.bodies.size());
    for (const auto& observed : neighborhoods) {
        const auto& query = observed.query;
        require(observed.matter == view && observed.contacts.fields == view->fields,
                "pressure neighborhood lost its immutable source before settlement");
        const auto extent = Vector3Double{query.searchRadiusMeters, query.searchRadiusMeters, query.searchRadiusMeters};
        batch.reads.push_back(
            {0,
             "prescribed pressure contact search",
             {world::subtractVectors(query.centerMeters, extent), world::addVectors(query.centerMeters, extent)}});
        const auto classify = [&](std::uint32_t other) {
            const auto hit = std::ranges::find(observed.candidates, other, &simulation::InteractionCandidate::point);
            return hit == observed.candidates.end() ? CandidateUse::outsideSphere : hit->use;
        };
        if (query.owner == 0) {
            for (std::uint32_t upper = 1; upper < fixture.bodies.size(); ++upper) {
                const auto expected = touching ? CandidateUse::contactInSupport : CandidateUse::noContactInSupport;
                require(classify(upper) == expected,
                        std::format("lower search misclassified upper pressure point {}", upper));
            }
        } else {
            const auto expected = run.unilateralSearch ? CandidateUse::outsideSphere
                                  : touching           ? CandidateUse::contactInSupport
                                                       : CandidateUse::noContactInSupport;
            require(classify(0) == expected,
                    std::format("upper pressure point {} misclassified its lower neighbor", query.owner));
        }

        for (const auto& patch : observed.contacts.patches) {
            if (!patch.oppositePoint) {
                continue;
            }
            const auto upper = query.owner == 0 ? *patch.oppositePoint : query.owner;
            require((query.owner == 0 && upper > 0) || *patch.oppositePoint == 0,
                    "pressure search nominated a contact between fine owners");
            ++observations.at(upper);
            const auto& expected = fixture.bodies.at(upper);
            compare(patch.areaSquareMeters, expected.faceAreaSquareMeters, 0, "pressure contact patch (m^2)");
            compare(patch.positionMeters.coordinateX, expected.faceCentroidMeters.coordinateX, 0,
                    "pressure contact centroid X (m)");
            compare(patch.positionMeters.coordinateY, expected.faceCentroidMeters.coordinateY, 0,
                    "pressure contact centroid Y (m)");
            compare(patch.positionMeters.coordinateZ, 0, 0, "pressure contact centroid Z (m)");
            require(patch.outwardUnitNormal == Vector3Double{0, 0, query.owner == 0 ? 1.0 : -1.0},
                    "pressure contact normal did not point out of its owner");
            // Forward each genuine observation. A bilateral read sends two orientations of the same exchange;
            // S09e must settle them once, together with the other fine patches on the lower body.
            const auto first = run.reverseProposal ? *patch.oppositePoint : query.owner;
            const auto second = run.reverseProposal ? query.owner : *patch.oppositePoint;
            const double signedPressure = (first == 0 ? 1 : -1) * run.direction * pressurePascals;
            batch.fluxes.push_back({first,
                                    second,
                                    context.interval,
                                    context.interval,
                                    {},
                                    0,
                                    0,
                                    {0, 0, signedPressure},
                                    transfer::RefinementContactSelection{observed.matter, query.supportMeters}});
        }
    }
    for (std::uint32_t point = 1; point < fixture.bodies.size(); ++point) {
        const std::size_t expectedObservations = touching ? (run.unilateralSearch ? 1 : 2) : 0;
        require(observations[point] == expectedObservations,
                std::format("upper pressure point {} has {} shared observations instead of {}", point,
                            observations[point], expectedObservations));
    }
}

refinement::RefinementFluxBatch pressureBatch(const PressureFixture& fixture, const PressureRun& run,
                                              const time::PhysicalInterval& sample, const world::MatterView& view,
                                              const graph::CalculationContext& context,
                                              std::span<const simulation::InteractionNeighborhood> neighborhoods) {
    refinement::RefinementFluxBatch batch;
    collectPressureContacts(fixture, run, view, context, neighborhoods, batch);
    if (batch.fluxes.empty()) {
        return batch;
    }
    const time::ExactSeconds directedPressure(run.direction * pressurePascals);
    const time::ExactSeconds elapsed = context.physicalInterval.beginSeconds - sample.beginSeconds;
    const time::ExactSeconds finish = elapsed + context.physicalInterval.durationSeconds;
    if (!run.rejectAfterFirstSubstep || elapsed == 0) {
        const double initialImpulse = world::roundRationalToBinary64(directedPressure * elapsed);
        const double finalImpulse = world::roundRationalToBinary64(directedPressure * finish);
        for (std::uint32_t point = 0; point < fixture.bodies.size(); ++point) {
            const auto& body = fixture.bodies[point];
            const double energy =
                pressureKineticJoules(body, finalImpulse) - pressureKineticJoules(body, initialImpulse);
            batch.energyExchanges.push_back({point, energy});
        }
    }
    return batch;
}

std::expected<std::vector<refinement::RefinementCandidate>, std::string> pressureTimeRequests(
    const graph::CalculationContext& context, const interval::Interval& root, const time::PhysicalInterval& sample) {
    // Two unequal cuts produce substeps of 0.025, 0.05 and 0.025 s in chronological order.
    for (const unsigned numerator : {1U, 3U}) {
        const time::ExactSeconds instant = sample.beginSeconds + sample.durationSeconds * numerator / 4;
        const auto& segment = context.physicalInterval;
        if (segment.beginSeconds < instant && instant < segment.beginSeconds + segment.durationSeconds) {
            auto cut = interval::bindPosition(root, {numerator, 4});
            if (!cut) {
                return std::unexpected("cannot bind the prescribed pressure substep within its exact sample");
            }
            return std::vector{
                refinement::RefinementCandidate{{"pressure reference",
                                                 context.area,
                                                 context.interval,
                                                 {pressureRegion, pressureRegion},
                                                 {"duration", "s", "prescribed impulse", 0, 0.01},
                                                 {refinement::ActivitySource::internalEvolution,
                                                  world::roundRationalToBinary64(segment.durationSeconds), true,
                                                  "prescribed pressure prefix requiring independent local energy"},
                                                 {refinement::RefinementAxis::time, *cut},
                                                 true},
                                                {1, 0},
                                                {}}};
        }
    }
    return std::vector<refinement::RefinementCandidate>{};
}
} // namespace

refinement::RefinementInputs prescribedPressureInputs(const PressureFixture& fixture, const PressureRun& run,
                                                      const interval::Interval& root,
                                                      const time::PhysicalInterval& sample, WorkQueue& readingQueue) {
    refinement::RefinementInputs inputs{
        .flux = interactionEngine::makeInteractionFluxLaw(
            readingQueue, fixture.bodies.size() + 1,
            [&](const auto& view,
                const auto&) -> std::expected<std::vector<simulation::InteractionNeighborhoodQuery>, std::string> {
                return pressureQueries(fixture, run, view);
            },
            [&](const auto& view, const auto& context,
                std::span<const simulation::InteractionNeighborhood> neighborhoods)
                -> std::expected<refinement::RefinementFluxBatch, std::string> {
                return pressureBatch(fixture, run, sample, view, context, neighborhoods);
            })};
    if (run.substeps) {
        inputs.requests = [&](const auto&, const auto& context) {
            return pressureTimeRequests(context, root, sample);
        };
    }
    return inputs;
}
} // namespace derivean::engine::test::interaction
