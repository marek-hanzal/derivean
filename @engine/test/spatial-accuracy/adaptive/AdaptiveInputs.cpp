#include "AdaptiveInputs.hpp"

#include "AdaptiveMatter.hpp"
#include "AdaptiveSignal.hpp"
#include "interval/fn/Intervals.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-contact/schema/MatterContactPatch.hpp"
#include "matter-contact/schema/MatterContactReading.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "refinement-evidence/schema/ActivityAssessment.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "refinement-request/fn/RefinementRegion.hpp"
#include "refinement-request/schema/AccuracyRequest.hpp"
#include "refinement-request/schema/RefinementChange.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include <optional>

namespace derivean::engine::test::spatialAccuracy::adaptive {
namespace {
namespace refinement = simulation::refinement;
using fixtures::checked;
using fixtures::compare;
} // namespace

simulation::refinement::RefinementRegion laneRegion(double startMeters, double readReachMeters) {
    constexpr double accuracyReachMeters = 0.375;
    return checked(simulation::refinement::makeRefinementRegion({laneOriginMeters.coordinateX + startMeters + 0.5,
                                                                 laneOriginMeters.coordinateY + 0.5,
                                                                 laneOriginMeters.coordinateZ + 0.5},
                                                                accuracyReachMeters, readReachMeters),
                   "create lane accuracy and read supports");
}

std::optional<refinement::RefinementCandidate> laneSpaceRequest(const world::MatterView& matter,
                                                                const simulation::graph::CalculationContext& context,
                                                                double startMeters,
                                                                std::optional<refinement::ActivitySource> signal,
                                                                bool known) {
    constexpr double readReachMeters = 0.75;
    const auto region = laneRegion(startMeters, readReachMeters);
    const auto activity = laneActivity(matter, region.accuracy, signal, known);
    if (activity == refinement::ActivityAssessment::quiet) {
        return std::nullopt;
    }
    const double largestCubicMeters = largestLaneOwnerCubicMeters(matter, region.accuracy);
    if (activity == refinement::ActivityAssessment::active && largestCubicMeters <= maximumOwnerCubicMeters) {
        return std::nullopt;
    }
    const refinement::AccuracyRequest request{
        "lane-space",
        context.area,
        context.interval,
        region,
        {"owner volume", "m³", "lane support", 0, maximumOwnerCubicMeters},
        {signal.value_or(refinement::ActivitySource::materialRange),
         known ? std::optional{largestCubicMeters} : std::nullopt, known,
         known ? "prescribed activity in a coarse owner" : "missing bound on the incoming lane signal"},
        {refinement::RefinementAxis::space, std::nullopt},
        true,
    };
    return refinement::RefinementCandidate{request, {1, 0}, {}};
}

refinement::RefinementCandidate laneTimeRequest(const simulation::graph::CalculationContext& context) {
    constexpr int fullControlDurationSeconds = 2;
    fixtures::require(context.physicalInterval.durationSeconds == fullControlDurationSeconds,
                      "time repair must describe the full two-second lane sample");
    const auto cut = simulation::interval::bindPosition(context.interval, {1, 2}).value();
    const refinement::AccuracyRequest request{
        "lane-time",
        context.area,
        context.interval,
        laneRegion(0, 0.75),
        {"interval duration", "s", "lane time", 0, 1},
        {refinement::ActivitySource::internalEvolution, static_cast<double>(fullControlDurationSeconds), true,
         "prescribed maximum interval for the lane control"},
        {refinement::RefinementAxis::time, cut},
        true,
    };
    return {request, {1, 0}, {}};
}

simulation::refinement::RefinementFluxBatch acrossLaneContact(const world::MatterView& matter,
                                                              const simulation::graph::CalculationContext& context) {
    constexpr double contactMeters = 1;
    constexpr double fluxJoulesPerSquareMeterSecond = 2;
    const auto face = laneBox(contactMeters, contactMeters);
    const auto source = checked(world::readAnalyticVolume(matter, laneBox(0, contactMeters)), "locate flux source");
    simulation::refinement::RefinementFluxBatch batch;
    double areaSquareMeters = 0;
    for (const auto& owner : source.contributions) {
        const auto contacts = checked(world::readMatterContacts(matter, owner.point, face), "read the lane interface");
        for (const auto& patch : contacts.patches) {
            if (patch.oppositePoint) {
                areaSquareMeters += patch.areaSquareMeters;
                batch.fluxes.push_back({owner.point,
                                        *patch.oppositePoint,
                                        context.interval,
                                        context.interval,
                                        {},
                                        fluxJoulesPerSquareMeterSecond});
            }
        }
    }
    // The full face has an independently known area of 1 m² for every partition of these cubes.
    compare(areaSquareMeters, 1, 1e-12, "refined lane shared contact area in m²");
    return batch;
}
} // namespace derivean::engine::test::spatialAccuracy::adaptive
