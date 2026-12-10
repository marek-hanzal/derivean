#include "cooling-schedule/fn/SampleCoolingSchedule.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

bool verifiesAcceptedRetryEndpoint() {
    struct Point {
        double observedSeconds = 0.0;
        bool event = false;
    };

    const auto evaluate = [](const Point& current, Point& trial, double step, double age, double, bool sample) {
        if (step > 1.0) {
            return false;
        }
        trial = Point{age + step, current.event || (!sample && age + step >= 1.0)};
        return true;
    };
    const auto read = [](const Point& point, double) {
        return point;
    };
    const auto sample = [&](CoolingStepCursor& cursor, Point& accepted, Point& trial, double seconds) {
        return sampleCoolingSchedule(cursor, accepted, trial, seconds, 2.0, 0.1, evaluate, read, {});
    };
    CoolingStepCursor cursor{.nextStepLimitSeconds = 2.0};
    Point accepted;
    Point trial;
    const auto before = sample(cursor, accepted, trial, std::nextafter(1.0, 0.0));
    const bool boundaryUnchanged = cursor.ageSeconds == 0.0 && !accepted.event;
    const auto at = sample(cursor, accepted, trial, 1.0);
    const bool boundaryAccepted = cursor.ageSeconds == 1.0 && accepted.event;
    const auto after = sample(cursor, accepted, trial, 1.5);

    CoolingStepCursor directCursor{.nextStepLimitSeconds = 2.0};
    Point directAccepted;
    Point directTrial;
    const auto direct = sample(directCursor, directAccepted, directTrial, 1.5);
    return before && !before->event && boundaryUnchanged && at && at->event && boundaryAccepted && after && direct &&
           direct->event && after->observedSeconds == direct->observedSeconds && after->event == direct->event &&
           cursor.ageSeconds == directCursor.ageSeconds;
}

} // namespace

int runCoolingScheduleTests() {
    const bool replay = verifiesAcceptedRetryEndpoint();
    std::printf("[cooling schedule] retry endpoint survives earlier fractional reads=%d\n", replay);
    return replay ? 0 : 1;
}

} // namespace derivean::simulation::test
