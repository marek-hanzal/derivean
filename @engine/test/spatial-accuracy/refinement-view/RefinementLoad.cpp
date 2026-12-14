#include "RefinementLoad.hpp"

#include "../PeakReadingCase.hpp"
#include "../SpatialReadingFixtures.hpp"
#include "RefinementGeometry.hpp"
#include "calculation-graph/schema/CalculationContext.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-evidence/fn/AssessActivity.hpp"
#include "refinement-evidence/schema/ActivityAssessment.hpp"
#include "refinement-evidence/schema/ActivityEvidence.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <utility>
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
        // Widnall and Peraire (2008), lecture L10, p. 3, derivation of equation (3) (docs/credits.md).
        // The moment of each force about the fixed origin is r × F.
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
    const auto coarse = store.read()->matter;
    fixtures::require(checkPartitionGeometry(source, coarse, {}).splitParents == 0,
                      "quiet display trial changed the initial partition");

    const auto requests = [coarse, &loads, assessment](const world::MatterView& matter,
                                                       const simulation::graph::CalculationContext& context) {
        std::vector<RefinementCandidate> candidates;
        if (assessment == ActivityAssessment::active) {
            for (const auto& load : loads) {
                constexpr double reachMeters = 1.0 / 32;
                const double positionMeters = load.positionMeters.coordinateX;
                const auto region = fixtures::peakBox(positionMeters - reachMeters, positionMeters + reachMeters);
                if (hasUnsplitParent(coarse, matter, region)) {
                    candidates.push_back(makeDisplayCandidate(
                        context, region, fixtures::peakBox(0, 1), "local load", "N", threshold,
                        world::computeVectorLength(load.forceNewtons), ActivitySource::interfaceLoad));
                }
            }
        }
        return candidates;
    };
    const auto loaded = advanceDisplayTrial(store, requests);
    const auto resolved = store.read()->matter;
    const std::array expectedRegions{fixtures::peakBox(0, 0.25), fixtures::peakBox(0.75, 1)};
    auto changes = checkPartitionGeometry(coarse, resolved, expectedRegions);
    const std::vector expectedFootprints{std::array{0.0, 0.25}, std::array{0.75, 1.0}};
    fixtures::require(changes.footprints == expectedFootprints &&
                          changes.splitParents == loaded.counts.refinedParents &&
                          loaded.relativeSecond == idle.relativeSecond + 1,
                      "the same loaded sample must split both outer slabs and keep both central slabs");

    const auto calm = advanceDisplayTrial(store, {});
    const auto still = store.read()->matter;
    fixtures::require(calm.counts.spatialRepairs == 0 && checkPartitionGeometry(resolved, still, {}).splitParents == 0,
                      "released load lost or changed the retained material partition");
    return {loads,      resultant, moment, localPeak, threshold,
            assessment, idle,      loaded, calm,      std::move(changes.footprints)};
}
} // namespace derivean::engine::test::spatialAccuracy::refinementView
