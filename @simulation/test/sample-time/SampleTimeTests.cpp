#include "SimulationTestSupport.hpp"
#include "interval/fn/Intervals.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"

#include <cmath>

namespace derivean::simulation::test {

int runSampleTimeTests() {
    using namespace time;
    using namespace interval;
    int failures = 0;

    constexpr std::uint64_t deepTimeSeconds = chronology::planetGenerationYears * chronology::secondsPerJulianYear;
    const auto start = deepTimeBoundary(0U, 4568U).value();
    requireSimulationCondition(failures, start.elapsedSeconds == ExactSeconds{0}, "step 0 starts at 0 s");
    const auto end = deepTimeBoundary(4568U, 4568U).value();
    requireSimulationCondition(failures, end.elapsedSeconds == ExactSeconds{deepTimeSeconds},
                               "final step reaches exact 4.568 Gyr horizon");

    const auto firstSample = prepareDeepTimeSample(start).value();
    requireSimulationCondition(failures, firstSample.physical.durationSeconds == ExactSeconds{deepTimeSeconds, 4568U},
                               "default Deep Time step is exactly 1 Myr");
    requireSimulationCondition(failures, validatePreparedSample(start, firstSample).has_value(),
                               "prepared Deep Time sample validates");

    const auto dayStart = enterDayTime(end).value();
    const auto thirdSecond = prepareDayTimeSample(dayStart, ExactSeconds{1U, 3U}).value();
    const auto twoThirds = prepareDayTimeSample(thirdSecond.after, ExactSeconds{1U, 3U}).value();
    const auto oneSecond = prepareDayTimeSample(twoThirds.after, ExactSeconds{1U, 3U}).value();
    requireSimulationCondition(failures, oneSecond.after.elapsedSeconds == ExactSeconds{deepTimeSeconds + 1U},
                               "three 1/3 s Day Time steps sum to exactly 1 s beyond 4.568 Gyr");

    const auto clock = oneSecond.after.elapsedSeconds.toSimulationClock();
    const auto unsignedDeepTime = static_cast<std::uint64_t>(deepTimeSeconds);
    const double reconstructedDelta =
        (clock.epochSeconds - static_cast<double>(unsignedDeepTime & ~std::uint64_t{0xFFFFFFFFULL})) +
        (clock.localSeconds - static_cast<double>(unsignedDeepTime & std::uint64_t{0xFFFFFFFFULL}));
    requireSimulationNear(failures, "SimulationClock preserves 1 s offset at 4.568 Gyr", reconstructedDelta, 1.0,
                          1.0e-12, "s");

    const auto root = rootInterval(1U);
    const auto half = intervalPart(root, 1U, 2U).value();
    const auto mapped = physicalInterval(firstSample.physical, half).value();
    requireSimulationCondition(failures,
                               mapped.beginSeconds + mapped.durationSeconds == firstSample.after.elapsedSeconds,
                               "second half subinterval meets sample end exactly");

    requireSimulationCondition(failures, !deepTimeBoundary(0U, 0U).has_value(), "zero stepCount rejected");
    requireSimulationCondition(failures, !deepTimeBoundary(5U, 4U).has_value(), "step beyond stepCount rejected");
    requireSimulationCondition(failures, !prepareDayTimeSample(dayStart, ExactSeconds{0}).has_value(),
                               "zero Day Time duration rejected");
    return failures;
}

} // namespace derivean::simulation::test
