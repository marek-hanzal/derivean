#include "refinement-evidence/fn/AssessActivity.hpp"
#include "refinement-evidence/schema/ActivityAssessment.hpp"
#include "refinement-evidence/schema/ActivityEvidence.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include <cmath>
#include <expected>
#include <span>
#include <string>

namespace derivean::simulation::refinement {
namespace {
bool validSource(ActivitySource source) {
    switch (source) {
    case ActivitySource::materialRange:
    case ActivitySource::interfaceLoad:
    case ActivitySource::incomingTransfer:
    case ActivitySource::internalEvolution:
        return true;
    }
    return false;
}

std::expected<ActivityAssessment, std::string> assessSignal(const ActivityEvidence& signal) {
    if (!validSource(signal.source) || !std::isfinite(signal.strictThreshold) ||
        (signal.maximumLower && !std::isfinite(*signal.maximumLower)) ||
        (signal.maximumUpper && !std::isfinite(*signal.maximumUpper)) ||
        (signal.maximumLower && signal.maximumUpper && *signal.maximumLower > *signal.maximumUpper)) {
        return std::unexpected("invalid activity evidence");
    }
    const bool witnessed = signal.maximumLower && *signal.maximumLower > signal.strictThreshold;
    const bool excluded = signal.maximumUpper && *signal.maximumUpper <= signal.strictThreshold;
    switch (signal.strictAssessment) {
    case ActivityAssessment::active:
        if (excluded) {
            return std::unexpected("activity witness contradicts its upper bound");
        }
        return ActivityAssessment::active;
    case ActivityAssessment::quiet:
        if (witnessed) {
            return std::unexpected("activity exclusion contradicts its lower bound");
        }
        return ActivityAssessment::quiet;
    case ActivityAssessment::unresolved:
        if (witnessed) {
            return ActivityAssessment::active;
        }
        return excluded ? ActivityAssessment::quiet : ActivityAssessment::unresolved;
    }
    return std::unexpected("invalid strict activity assessment");
}
} // namespace

std::expected<ActivityAssessment, std::string> assessActivity(std::span<const ActivityEvidence> evidence) {
    auto result = evidence.empty() ? ActivityAssessment::unresolved : ActivityAssessment::quiet;
    for (const auto& signal : evidence) {
        const auto assessment = assessSignal(signal);
        if (!assessment) {
            return std::unexpected(assessment.error());
        }
        if (*assessment == ActivityAssessment::active || result == ActivityAssessment::quiet) {
            result = *assessment;
        }
    }
    return result;
}
} // namespace derivean::simulation::refinement
