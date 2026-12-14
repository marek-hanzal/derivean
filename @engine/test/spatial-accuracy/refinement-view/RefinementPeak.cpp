#include "RefinementPeak.hpp"

#include "../PeakReadingCase.hpp"
#include "../SpatialReadingFixtures.hpp"
#include "RefinementDensity.hpp"
#include "calculation-graph/schema/CalculationContext.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-range/fn/ReadRange.hpp"
#include "matter-range/schema/RangeQuantity.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-evidence/schema/ActivityAssessment.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <utility>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::refinementView {
namespace {
double peakMass(const world::MatterView& matter) {
    const auto total = fixtures::checked(world::readAnalyticVolume(matter, fixtures::peakBox(0, 1)), "display mass");
    const auto found = std::ranges::find(total.components, fixtures::peakComponent, &world::ComponentMass::component);
    fixtures::require(found != total.components.end(), "display trial lost the peak component");
    return found->kilograms;
}

struct PeakPartition {
    PartitionMeasurement measurement;
    world::MatterView matter;
};

PeakPartition measurePartition(const world::MatterView& source, double tolerance, bool uniform) {
    using namespace simulation::refinement;
    auto store = beginDisplayTrial(source);
    const auto coarsePoints = source->fields->extents.size();
    const auto requests = [coarsePoints, tolerance, uniform](const world::MatterView& matter,
                                                             const simulation::graph::CalculationContext& context) {
        // This control requests one geometric split near the witness. The same represented field
        // is then read at the certified tolerance from the confirmed inventory.
        if (matter->fields->extents.size() > coarsePoints) {
            return std::vector<RefinementCandidate>{};
        }
        const auto evidence = densityEvidence(matter, tolerance);
        if (evidence.assessment != ActivityAssessment::active) {
            return std::vector<RefinementCandidate>{};
        }
        auto accuracy = fixtures::peakBox(0, 1);
        if (!uniform) {
            const auto range =
                fixtures::checked(world::readRange(matter, densityTrace(0, 1),
                                                   {world::RangeQuantity::componentDensity, fixtures::peakComponent,
                                                    referenceAllowance, tolerance}),
                                  "locate the S09e display witness");
            fixtures::require(range.maximum.has_value(), "active display peak has no located bound");
            const auto witnessMeters = range.maximum->positionMeters.coordinateX;
            constexpr double reachMeters = 1.0 / 64;
            accuracy = fixtures::peakBox(witnessMeters - reachMeters, witnessMeters + reachMeters);
        }
        fixtures::require(evidence.bounds.maximumUpper.has_value(), "active display peak lacks its error bound");
        return std::vector{makeDisplayCandidate(context, accuracy, fixtures::peakBox(0, 1), "density", "kg/m^3",
                                                tolerance, *evidence.bounds.maximumUpper,
                                                ActivitySource::materialRange)};
    };
    const auto measurement = advanceDisplayTrial(store, requests);
    return {measurement, store.read()->matter};
}
} // namespace

PeakExperiment measurePeak(const world::MatterView& source, const ProfileLinear& reference, double tolerance) {
    using namespace simulation::refinement;
    const auto local = measurePartition(source, tolerance, false);
    const auto uniform = measurePartition(source, tolerance, true);
    const auto originalMass = peakMass(source);
    for (const auto& matter : {local.matter, uniform.matter}) {
        const auto currentMass = peakMass(matter);
        fixtures::compare(currentMass, originalMass, fixtures::peakMassToleranceKilograms,
                          "display conserved mass (kg)");
        fixtures::compare(currentMass, fixtures::expectedPeakMassKilograms(0, 1, reference[1].coordinateMetres),
                          fixtures::peakMassToleranceKilograms, "display mass against analytic input (kg)");
    }

    const auto coarsePoints = source->fields->extents.size();
    std::vector<std::array<double, 2>> changedFootprints;
    for (std::size_t point = 0; point < coarsePoints; ++point) {
        const auto& original = source->fields->extents[point];
        if (original.cornersMeters != local.matter->fields->extents[point].cornersMeters) {
            const auto bounds = world::volumeBounds(original);
            const std::array footprint{bounds.lowerMeters.coordinateX, bounds.upperMeters.coordinateX};
            if (std::ranges::find(changedFootprints, footprint) == changedFootprints.end()) {
                changedFootprints.push_back(footprint);
            }
        }
    }
    const auto evidence = densityEvidence(source, tolerance);
    fixtures::require((evidence.assessment == ActivityAssessment::active) == !changedFootprints.empty(),
                      "display bound and actual S03 repair disagree");
    fixtures::require(uniform.measurement.afterPoints == coarsePoints * (changedFootprints.empty() ? 1 : 2),
                      "uniform display comparison did not split every source owner exactly once");
    return {local.measurement, uniform.measurement, std::move(changedFootprints),
            compareReadouts(local.matter, uniform.matter, reference, tolerance)};
}
} // namespace derivean::engine::test::spatialAccuracy::refinementView
