#include "DirectReading.hpp"
#include "planet-run/CheckPlanetRun.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include <charconv>
#include <cstdio>

namespace derivean::engine::test {
namespace {
template <class Number> Number parse(std::string_view input) {
    Number value{};
    const auto result = std::from_chars(input.data(), input.data() + input.size(), value);
    require(result.ec == std::errc{} && result.ptr == input.data() + input.size(),
            std::format("invalid numeric argument '{}'", input));
    if constexpr (std::floating_point<Number>) {
        require(std::isfinite(value), "planet coordinates must be finite");
    }
    return value;
}

std::string number(double value) {
    require(std::isfinite(value), "cannot serialize a nonfinite measurement");
    return std::format("{}", value);
}

std::string coordinates(world::Vector3Double value) {
    return std::format("[{},{},{}]", number(value.coordinateX), number(value.coordinateY), number(value.coordinateZ));
}

std::string measurement(const planetView::Reading& reading) {
    const auto& state = reading.state;
    const auto& material = reading.material;
    return std::format(
        R"("positionMeters":{},"occupied":{},"point":{},"signedHeightMeters":{},"depthMeters":{},)"
        R"("referenceRadiusMeters":{},"centerOfMassMeters":{},"gravityMetersPerSecondSquared":{},)"
        R"("temperatureKelvin":{},"pressurePascals":{},"densityKilogramsPerCubicMeter":{},)"
        R"("ironMassPercent":{},"liquidMassPercent":{},"massKilograms":{},"volumeCubicMeters":{},"internalEnergyJoules":{})",
        coordinates(reading.positionMeters), material.has_value(), material ? std::to_string(material->point) : "null",
        number(reading.signedHeightMeters), reading.depthMeters ? number(*reading.depthMeters) : "null",
        number(reading.reference.radiusMeters), coordinates(reading.reference.centerOfMassMeters),
        number(reading.gravityMetersPerSecondSquared), state ? number(state->temperatureKelvin) : "null",
        state ? number(state->pressurePascals) : "null",
        material ? number(material->densityKilogramsPerCubicMeter) : "null",
        state ? number(reading.ironMassPercent.value()) : "null",
        state ? number(reading.liquidMassPercent.value()) : "null", material ? number(material->massKilograms) : "null",
        material ? number(material->volumeCubicMeters) : "null", state ? number(state->internalEnergyJoules) : "null");
}
} // namespace

bool queryPlanet(std::span<char*> arguments) try {
    using namespace planetChecks;
    require(arguments.size() == 8,
            "expected --planet-query <seed> <refinement> <step count> <step> <x meters> <y meters> <z meters>");
    const Configuration configuration{parse<std::uint64_t>(arguments[1]), parse<unsigned>(arguments[2]),
                                      parse<std::uint64_t>(arguments[3]), parse<std::uint64_t>(arguments[4])};
    const world::Vector3Double position{parse<double>(arguments[5]), parse<double>(arguments[6]),
                                        parse<double>(arguments[7])};
    planetRun::PlanetRun run;
    accept(run.start(configuration));
    const auto status = settled(run, Phase::paused, std::chrono::seconds{300});
    const auto& sample = *status.snapshot->sample;
    const auto& fields = *sample.matter->fields;
    const auto& time = sample.time;
    checkTime(time, configuration.targetStep, configuration.stepCount);
    require(status.configuration == configuration && status.targetStep == time.step && fields.revision == time.step + 1,
            "CPU query did not reach the requested configuration and revision");
    const auto reading = directReading(*status.snapshot, {position});
    require(run.read().snapshot == status.snapshot, "query advanced the clock");
    const auto output = std::format(
        R"({{"seed":"{}","surfaceRefinements":{},"pointCount":{},"stepCount":"{}","step":"{}","revision":"{}",)"
        R"("elapsedSeconds":"{}","ageYears":"{}",{}}})",
        configuration.seed, configuration.surfaceRefinements, fields.extents.size(), time.stepCount, time.step,
        fields.revision, time.elapsedSeconds.str(), planetRun::ageYears(time).str(), measurement(reading));
    std::puts(output.c_str());
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09 CPU query failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
