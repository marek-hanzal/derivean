#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-query/schema/QueryNumericalQuality.hpp"
#include "matter-range/fn/ReadRange.hpp"
#include "matter-range/schema/RangeRequest.hpp"
#include "matter-range/schema/StrictExceedance.hpp"
#include "refinement-evidence/fn/AssessActivity.hpp"
#include "refinement-evidence/schema/ActivityAssessment.hpp"
#include "refinement-evidence/schema/ActivityEvidence.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "refinement-numerics/fn/OutwardRounding.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cmath>
#include <expected>
#include <optional>
#include <string>

namespace derivean::simulation::refinement {
std::expected<ActivityEvidence, std::string> readMaterialActivity(const world::MatterView& view, world::SpaceBox region,
                                                                  world::RangeRequest request,
                                                                  std::optional<double> maximumRepresentationError) {
    if (!request.strictThreshold || (maximumRepresentationError && (!std::isfinite(*maximumRepresentationError) ||
                                                                    *maximumRepresentationError < 0))) {
        return std::unexpected(
            "material activity requires a threshold and a finite nonnegative representation error when supplied");
    }
    const auto reading = world::readRange(view, region, request);
    if (!reading) {
        return std::unexpected(reading.error());
    }

    ActivityEvidence evidence{ActivitySource::materialRange, *request.strictThreshold};
    if (!maximumRepresentationError) {
        evidence.reason = "the represented field has no certified physical error";
        return evidence;
    }
    evidence.reason = reading->reason;
    if (!reading->touchesMatter && reading->quality == world::QueryNumericalQuality::certifiedEnclosure) {
        evidence.strictAssessment = ActivityAssessment::quiet;
        return evidence;
    }
    // The exact threshold comparison precedes the binary64 endpoint conversion and its accuracy check.
    if (*maximumRepresentationError == 0) {
        if (reading->strictExceedance == world::StrictExceedance::yes) {
            evidence.strictAssessment = ActivityAssessment::active;
        } else if (reading->strictExceedance == world::StrictExceedance::no && reading->maximum) {
            evidence.strictAssessment = ActivityAssessment::quiet;
        }
    }
    if (reading->quality == world::QueryNumericalQuality::certifiedEnclosure && reading->maximum) {
        const auto error = world::rationalCoordinate(*maximumRepresentationError);
        auto lower = world::rationalCoordinate(reading->maximum->lower);
        auto upper = world::rationalCoordinate(reading->maximum->upper);
        lower -= error;
        upper += error;
        evidence.maximumLower = finiteOutwardBound(lower, false);
        evidence.maximumUpper = finiteOutwardBound(upper, true);
        if (!evidence.maximumLower || !evidence.maximumUpper) {
            evidence.reason = "physical signal enclosure exceeds finite limits";
        }
    }
    return evidence;
}
} // namespace derivean::simulation::refinement
