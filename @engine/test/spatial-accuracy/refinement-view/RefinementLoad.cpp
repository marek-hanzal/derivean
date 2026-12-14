#include "RefinementLoad.hpp"

#include "../PeakReadingCase.hpp"
#include "../SpatialReadingFixtures.hpp"
#include "calculation-graph/schema/CalculationContext.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-evidence/fn/AssessActivity.hpp"
#include "refinement-evidence/schema/ActivityAssessment.hpp"
#include "refinement-evidence/schema/ActivityEvidence.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::refinementView {
LoadExperiment measureLoad(const world::MatterView& source) {
    using namespace simulation::refinement;
    constexpr double threshold = 5;
    constexpr std::array loads{PrescribedLoad{{0.125, 0.375, 0.625}, {8, 0, 0}},
                               PrescribedLoad{{0.875, 0.375, 0.625}, {-8, 0, 0}}};
    world::Vector3Double resultant{};
    world::Vector3Double moment{};
    double localPeak = 0;
    for (const auto& load : loads) {
        resultant = world::addVectors(resultant, load.forceNewtons);
        // Widnall and Peraire, L10, p. 3: the moment of each force about the fixed origin is r × F.
        moment = world::addVectors(moment, world::computeCrossProduct(load.positionMeters, load.forceNewtons));
        localPeak = std::max(localPeak, world::computeVectorLength(load.forceNewtons));
    }
    const std::array applied{ActivityEvidence{ActivitySource::interfaceLoad, threshold, localPeak, localPeak}};
    const std::array released{ActivityEvidence{ActivitySource::interfaceLoad, threshold, 0.0, 0.0}};
    const auto assessment = fixtures::checked(assessActivity(applied), "display local load gate");
    fixtures::require(resultant == world::Vector3Double{} && moment == world::Vector3Double{} &&
                          assessment == ActivityAssessment::active &&
                          fixtures::checked(assessActivity(released), "display released load gate") ==
                              ActivityAssessment::quiet,
                      "display load must be locally active with zero resultant and moment, then become quiet");
    auto store = beginDisplayTrial(source);
    const auto idle = advanceDisplayTrial(store, {});
    const auto requests = [coarsePoints = idle.afterPoints, &loads, assessment](
                              const world::MatterView& matter, const simulation::graph::CalculationContext& context) {
        std::vector<RefinementCandidate> candidates;
        if (assessment == ActivityAssessment::active && matter->fields->extents.size() == coarsePoints) {
            for (const auto& load : loads) {
                constexpr double reachMeters = 1.0 / 32;
                const double positionMeters = load.positionMeters.coordinateX;
                const auto region = fixtures::peakBox(positionMeters - reachMeters, positionMeters + reachMeters);
                candidates.push_back(makeDisplayCandidate(context, region, fixtures::peakBox(0, 1), "local load", "N",
                                                          threshold, world::computeVectorLength(load.forceNewtons),
                                                          ActivitySource::interfaceLoad));
            }
        }
        return candidates;
    };
    const auto loaded = advanceDisplayTrial(store, requests);
    fixtures::require(loaded.afterPoints > idle.afterPoints, "local load did not split any material");
    const auto resolved = store.read()->matter;
    const auto calm = advanceDisplayTrial(store, {});
    const auto still = store.read()->matter;
    fixtures::require(calm.afterPoints == loaded.afterPoints && calm.counts.spatialRepairs == 0 &&
                          std::ranges::equal(resolved->fields->extents, still->fields->extents, {},
                                             &world::MaterialVolume::cornersMeters,
                                             &world::MaterialVolume::cornersMeters),
                      "released load lost or changed the retained material partition");
    return {loads, resultant, moment, localPeak, threshold, assessment, idle, loaded, calm};
}
} // namespace derivean::engine::test::spatialAccuracy::refinementView
