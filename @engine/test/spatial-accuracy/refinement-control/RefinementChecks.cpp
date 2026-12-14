#include "RefinementChecks.hpp"

#include "../ProfileRepresentation.hpp"
#include "../SpatialReadingFixtures.hpp"
#include "RefinementDensity.hpp"
#include "RefinementLoad.hpp"
#include "RefinementPeak.hpp"
#include "RefinementReadout.hpp"
#include "RefinementTrial.hpp"
#include "RefinementVolumeError.hpp"
#include "refinement-evidence/schema/ActivityAssessment.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <exception>
#include <format>
#include <optional>
#include <string_view>

namespace derivean::engine::test::spatialAccuracy {
namespace {
using namespace refinementControl;
using simulation::refinement::ActivityAssessment;

auto coarseObservations(const world::MatterView& source) {
    auto samples = coarseCoordinatesMeters;
    std::ranges::transform(coarseCoordinatesMeters, samples.begin(), [&](double coordinate) {
        return densityReading(source, coordinate);
    });
    return samples;
}

void reportPartition(std::string_view name, const PartitionMeasurement& measurement) {
    std::puts(
        std::format(
            "  {} t={} s | volumes {} -> {} | {} evaluations | retained {} B | copied {} B | peak {} B | {:.3f} ms",
            name, measurement.relativeSecond, measurement.beforePoints, measurement.afterPoints,
            measurement.counts.evaluations, measurement.retainedBytes, measurement.counts.copiedFieldBytes,
            measurement.counts.peakCandidateBytes, measurement.milliseconds)
            .c_str());
}

void reportReadout(std::string_view name, const DensityReadout& readout) {
    std::puts(std::format("    {}: {} cells, {} queries, bound {:.6g}, reference error {:.6g} kg/m^3, {:.3f} ms", name,
                          readout.cells.size(), readout.queries, readout.maximumErrorBound,
                          readout.maximumReferenceError, readout.milliseconds)
                  .c_str());
}

void checkPeakControls(double positionMeters, const decltype(coarseCoordinatesMeters)& quietSamples) {
    const auto source = densityFixture(positionMeters);
    const auto reference = densityReference(positionMeters);
    const auto samples = coarseObservations(source);
    fixtures::require(samples == quietSamples, "known peak changed a coarse reading relative to the quiet control");
    const auto witness = std::ranges::max(samples);

    const auto volume = measurePeak(source, reference);
    std::puts(std::format("refinement peak x={:.2f} m | {} kg | volume error {:.6g} -> local {:.6g}, uniform {:.6g}"
                          " kg/m^3 | target {} kg/m^3",
                          positionMeters, volume.totalMassKilograms, volume.originalDensityError,
                          volume.local.densityError, volume.uniform.densityError, volumeDensityTolerance)
                  .c_str());
    for (const auto& bounds : volume.changedFootprints) {
        std::puts(std::format("  local parent interval x=[{:.6g}, {:.6g}] m", bounds[0], bounds[1]).c_str());
    }
    reportPartition("local volume", volume.local.measurement);
    reportPartition("uniform volume", volume.uniform.measurement);

    for (const double tolerance : densityTolerances) {
        const auto evidence = densityEvidence(source, tolerance);
        const auto expected = reference[1].densityKilogramsPerCubicMetre > tolerance ? ActivityAssessment::active
                                                                                     : ActivityAssessment::quiet;
        const auto samplesOnly = densityEvidence(source, tolerance, witness);
        fixtures::require(
            evidence.assessment == expected && samplesOnly.assessment == ActivityAssessment::unresolved &&
                !samplesOnly.bounds.maximumUpper,
            std::format("incorrect evidence at peak x={} m and tolerance {} kg/m^3", positionMeters, tolerance));
        const auto readouts = compareReadouts(source, reference, tolerance);
        constexpr auto coarseCellCount = coarseCoordinatesMeters.size() - 1;
        fixtures::require(
            expected == ActivityAssessment::active
                ? readouts.local.cells.size() < readouts.uniform.cells.size()
                : readouts.local.cells.size() == coarseCellCount && readouts.uniform.cells.size() == coarseCellCount,
            std::format("unexpected cut sizes at peak x={} m and tolerance {} kg/m^3", positionMeters, tolerance));
        verifyPreservedReadout(volume.local.matter, readouts.local);
        verifyPreservedReadout(volume.uniform.matter, readouts.uniform);
        std::puts(std::format("  cut tolerance {} kg/m^3 | known {} | five samples unresolved", tolerance,
                              expected == ActivityAssessment::active ? "active" : "quiet")
                      .c_str());
        reportReadout("local", readouts.local);
        reportReadout("uniform", readouts.uniform);
    }
}
} // namespace

bool checkRefinementControls() try {
    const auto quiet = densityFixture(std::nullopt);
    const auto samples = coarseObservations(quiet);
    fixtures::require(std::ranges::all_of(samples,
                                          [](double density) {
                                              return density == 0;
                                          }),
                      "the five quiet-control samples must be zero");
    for (const double tolerance : densityTolerances) {
        const auto evidence = densityEvidence(quiet, tolerance);
        fixtures::require(evidence.assessment == ActivityAssessment::quiet && evidence.bounds.maximumUpper == 0,
                          "the quiet control requires a proved zero upper bound");
    }
    for (const double positionMeters : peakPositionsMeters) {
        checkPeakControls(positionMeters, samples);
    }

    const auto force = measureLoad(quiet);
    std::puts(std::format("refinement load | maximum local {} N | threshold {} N | zero resultant and moment",
                          force.localPeakNewtons, force.thresholdNewtons)
                  .c_str());
    for (const auto& bounds : force.loadedFootprints) {
        std::puts(std::format("  loaded parent interval x=[{}, {}] m", bounds[0], bounds[1]).c_str());
    }
    reportPartition("idle", force.idle);
    reportPartition("loaded", force.loaded);
    reportPartition("released", force.released);
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "refinement controls failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
