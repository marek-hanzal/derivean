#include "PeakReadingCase.hpp"

#include "ProfileRepresentation.hpp"
#include "SpatialReadingFixtures.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-query/schema/QueryNumericalQuality.hpp"
#include "matter-range/fn/ReadRange.hpp"
#include "matter-range/schema/RangeRequest.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "refinement-control/RefinementDensity.hpp"
#include "refinement-control/RefinementReadout.hpp"
#include "refinement-evidence/fn/AssessActivity.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <format>
#include <optional>
#include <ratio>
#include <utility>

namespace derivean::engine::test::spatialAccuracy::fixtures {
namespace {
using namespace refinementControl;
using simulation::refinement::ActivityAssessment;

constexpr double activityThresholdKilogramsPerCubicMeter = 1;

void checkObservations(const world::MatterView& source, const world::MatterView& homogeneous,
                       const ProfileLinear& reference) {
    const auto represented = densityEvidence(source, activityThresholdKilogramsPerCubicMeter);
    require(represented.assessment == ActivityAssessment::active && represented.bounds.maximumLower &&
                represented.bounds.maximumUpper,
            "the stored peak must activate refinement even when all coarse samples are zero");
    compare(*represented.bounds.maximumLower, 2, referenceAllowance, "stored maximum lower bound (kg/m^3)");
    compare(*represented.bounds.maximumUpper, 2, referenceAllowance, "stored maximum upper bound (kg/m^3)");

    const double peakMeters = reference[1].coordinateMetres;
    for (const int divisions : {4, 10, 100}) {
        const auto start = std::chrono::steady_clock::now();
        double maximum = 0;
        double referenceMaximum = 0;
        double maximumPointError = 0;
        for (int mark = 0; mark <= divisions; ++mark) {
            const double coordinateMeters = static_cast<double>(mark) / divisions;
            const double observed = densityReading(source, coordinateMeters);
            const double expected = readProfileDensity(reference, coordinateMeters);
            maximumPointError = std::max(maximumPointError, std::abs(observed - expected));
            maximum = std::max(maximum, observed);
            referenceMaximum = std::max(referenceMaximum, expected);
        }
        const double microseconds =
            std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - start).count();
        compare(
            maximumPointError, 0, referenceAllowance,
            std::format("peak at {} m with {} observations, worst point error (kg/m^3)", peakMeters, divisions + 1));
        if (divisions == 4) {
            compare(maximum, 0, 0, "five observations missed the stored peak (kg/m^3)");
            for (const double coordinateMeters : coarseCoordinatesMeters) {
                compare(densityReading(homogeneous, coordinateMeters), 0, 0, "five homogeneous observations (kg/m^3)");
            }
        }

        // A rounded positive observation supplies a lower witness to within one binary64 spacing.
        const double witness = std::nextafter(maximum, 0.0);
        const auto samples = densityEvidence({}, activityThresholdKilogramsPerCubicMeter, witness);
        const auto expected = referenceMaximum > activityThresholdKilogramsPerCubicMeter
                                  ? ActivityAssessment::active
                                  : ActivityAssessment::unresolved;
        require(samples.assessment == expected && !samples.bounds.maximumUpper,
                std::format("observations supplied unexpected interval evidence at x={} m with {} samples", peakMeters,
                            divisions + 1));
        const auto reread = densityEvidence(source, activityThresholdKilogramsPerCubicMeter);
        require(reread.assessment == represented.assessment &&
                    reread.bounds.maximumLower == represented.bounds.maximumLower &&
                    reread.bounds.maximumUpper == represented.bounds.maximumUpper,
                "changing only observation density changed the decision over the stored field");
        std::printf("S09h peak x=%.2f m | %d samples | maximum %.12g | peak error %.6g | worst point error %.3g kg/m^3 "
                    "| samples %s, stored active | %.3f us\n",
                    peakMeters, divisions + 1, maximum, std::abs(2 - maximum), maximumPointError,
                    samples.assessment == ActivityAssessment::active ? "active" : "unresolved", microseconds);
    }
}

void checkAccuracy(const world::MatterView& source, const ProfileLinear& reference) {
    constexpr double coarseTolerance = 0.75;
    constexpr double fineTolerance = 0.09375;
    const auto coarse = compareReadouts(source, reference, coarseTolerance);
    const auto fine = compareReadouts(source, reference, fineTolerance);
    require(fine.local.cells.size() > coarse.local.cells.size() && fine.local.queries > coarse.local.queries &&
                fine.local.maximumReferenceError < coarse.local.maximumReferenceError &&
                fine.local.maximumErrorBound < coarse.local.maximumErrorBound &&
                fine.local.queries < fine.uniform.queries,
            "tighter evaluation must reduce the measured and bounded density errors with local refinement");
    for (const auto& [tolerance, readouts] : {std::pair{coarseTolerance, &coarse}, std::pair{fineTolerance, &fine}}) {
        const auto& local = readouts->local;
        const auto& uniform = readouts->uniform;
        std::printf("S09h peak x=%.2f m | target %.6g kg/m^3 | local %zu cells, %zu queries, bound %.9g, error %.9g "
                    "kg/m^3, %.3f ms | uniform %zu queries, bound %.9g, error %.9g kg/m^3, %.3f ms\n",
                    reference[1].coordinateMetres, tolerance, local.cells.size(), local.queries,
                    local.maximumErrorBound, local.maximumReferenceError, local.milliseconds, uniform.queries,
                    uniform.maximumErrorBound, uniform.maximumReferenceError, uniform.milliseconds);
    }
}

double measuredPeakMassKilograms(const world::MatterView& source) {
    const auto volume = checked(world::readVolume(source, peakBox(0, 1)), "integrate stored peak inventory");
    require(volume.fields == source->fields, "volume read lost its committed inventory");
    const auto component = std::ranges::find(volume.components, peakComponent, &world::ComponentMass::component);
    require(component != volume.components.end(), "peak inventory has no measured constituent");
    return component->kilograms;
}

void checkMissingDescription(const world::MatterView& source, double peakMeters, const world::MatterView& homogeneous) {
    const auto region = densityTrace(0, 1);
    const world::RangeRequest request{world::RangeQuantity::componentDensity, peakComponent, referenceAllowance, 1.75};
    const auto constant = checked(world::readRange(homogeneous, region, request), "read the known homogeneous field");
    const auto quiet = densityEvidence(homogeneous, activityThresholdKilogramsPerCubicMeter);
    require(constant.fields == homogeneous->fields && constant.touchesMatter &&
                constant.quality == world::QueryNumericalQuality::certifiedEnclosure && constant.minimum &&
                constant.maximum && constant.minimum->lower == 0 && constant.maximum->upper == 0 &&
                constant.strictExceedance == world::StrictExceedance::no &&
                quiet.assessment == ActivityAssessment::quiet && quiet.bounds.maximumUpper == 0,
            "occupied homogeneous material must certify that the tracked constituent is absent everywhere");

    require(!world::readRange({}, region, request) && !world::readVolume({}, peakBox(0, 1)) &&
                !world::readPosition({}, region.lowerMeters),
            "without a committed field the read API must not synthesize a profile from observations");

    auto inputs = peakInputs(peakMeters, {});
    for (auto& input : inputs) {
        input.fieldGradients.clear();
    }
    const auto withoutGradients = checked(world::makeMatterView(inputs, peakRevision, peakLayout(0.25)),
                                          "commit inventory without peak gradients");
    const auto retainedMass = measuredPeakMassKilograms(withoutGradients);
    compare(retainedMass, 0.10, peakMassToleranceKilograms, "integral of the prescribed peak (kg)");
    compare(retainedMass, measuredPeakMassKilograms(source), peakMassToleranceKilograms,
            "constituent mass retained after discarding gradients (kg)");
    const auto reduced = checked(world::readRange(withoutGradients, region, request), "read owner averages");
    require(reduced.fields == withoutGradients->fields &&
                reduced.quality == world::QueryNumericalQuality::certifiedEnclosure && reduced.maximum &&
                reduced.strictExceedance == world::StrictExceedance::no &&
                densityEvidence(source, *request.strictThreshold).assessment == ActivityAssessment::active,
            "the average-only field must miss the original peak despite its retained inventory");
    compare(reduced.maximum->upper, 1.5, referenceAllowance, "maximum of the owner averages (kg/m^3)");

    using simulation::refinement::assessActivity;
    using simulation::refinement::readMaterialActivity;
    const std::array evidence{checked(readMaterialActivity(withoutGradients, region, request, std::nullopt),
                                      "read with no certified representation error")};
    require(checked(assessActivity(evidence), "decide with unknown representation error") ==
                    ActivityAssessment::unresolved &&
                !evidence.front().maximumLower && !evidence.front().maximumUpper && !evidence.front().reason.empty(),
            "a precise read of owner averages must not invent a physical bound on the lost peak");
    std::printf("S09h peak x=%.2f m | homogeneous upper 0 | averages upper %.12g, peak error %.6g kg/m^3 | "
                "retained %.12g kg | physical decision >%.2f kg/m^3 unresolved without gradients\n",
                peakMeters, reduced.maximum->upper, 2 - reduced.maximum->upper, retainedMass, *request.strictThreshold);
}
} // namespace

void checkPeakAcceptance(const world::MatterView& source, double peakMeters) {
    const auto homogeneous = densityFixture(std::nullopt);
    const auto reference = densityReference(peakMeters);
    checkObservations(source, homogeneous, reference);
    checkAccuracy(source, reference);
    checkMissingDescription(source, peakMeters, homogeneous);
}
} // namespace derivean::engine::test::spatialAccuracy::fixtures
