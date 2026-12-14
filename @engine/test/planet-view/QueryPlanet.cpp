#include "DirectNeighborhoods.hpp"
#include "DirectReading.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "planet-run/CheckPlanetRun.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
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

std::string number(std::optional<double> value) {
    return value ? number(*value) : "null";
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
        R"("accelerationMetersPerSecondSquared":{},"potentialJoulesPerKilogram":{},)"
        R"("temperatureKelvin":{},"pressurePascals":{},"densityKilogramsPerCubicMeter":{},)"
        R"("ironMassPercent":{},"liquidMassPercent":{},"massKilograms":{},"volumeCubicMeters":{},"internalEnergyJoules":{})",
        coordinates(reading.positionMeters), material.has_value(), material ? std::to_string(material->point) : "null",
        number(reading.signedHeightMeters), reading.depthMeters ? number(*reading.depthMeters) : "null",
        number(reading.reference.radiusMeters), coordinates(reading.reference.centerOfMassMeters),
        number(reading.gravityMetersPerSecondSquared), coordinates(reading.gravity.accelerationMetersPerSecondSquared),
        number(reading.gravity.potentialJoulesPerKilogram), state ? number(state->temperatureKelvin) : "null",
        state ? number(state->pressurePascals) : "null",
        material ? number(material->densityKilogramsPerCubicMeter) : "null",
        state ? number(reading.ironMassPercent.value()) : "null",
        state ? number(reading.liquidMassPercent.value()) : "null", material ? number(material->massKilograms) : "null",
        material ? number(material->volumeCubicMeters) : "null", state ? number(state->internalEnergyJoules) : "null");
}

std::string components(const planetView::NeighborhoodReading& reading) {
    std::string output;
    for (const auto& mass : reading.volume.components) {
        const auto liquid =
            std::ranges::find(reading.liquidComponents, mass.component, &world::ComponentMass::component);
        if (!output.empty()) {
            output += ',';
        }
        output += std::format(R"({{"component":{},"massKilograms":{},"liquidMassKilograms":{}}})", mass.component,
                              number(mass.kilograms),
                              number(liquid == reading.liquidComponents.end() ? 0 : liquid->kilograms));
    }
    return '[' + output + ']';
}

std::string neighborhood(const planetView::NeighborhoodReading& reading) {
    const auto& volume = reading.volume;
    const auto iron = world::massFraction(volume, simulation::thermodynamics::ironComponent);
    return std::format(
        R"({{"halfWidthMeters":{},"queryCubicMeters":{},"occupiedCubicMeters":{},"massKilograms":{},)"
        R"("internalEnergyJoules":{},"occupiedMeanDensityKilogramsPerCubicMeter":{},"ironMassPercent":{},)"
        R"("massWeightedTemperatureKelvin":{},"occupiedVolumeWeightedPressurePascals":{},)"
        R"("liquidMassKilograms":{},"liquidMassPercent":{},"components":{}}})",
        number(reading.halfWidthMeters), number(volume.queryCubicMeters), number(volume.occupiedCubicMeters),
        number(world::totalMassKilograms(volume)), number(volume.internalEnergyJoules),
        number(world::occupiedMeanDensityKilogramsPerCubicMeter(volume)), iron ? number(100 * *iron) : "null",
        number(reading.massWeightedTemperatureKelvin), number(reading.occupiedVolumeWeightedPressurePascals),
        number(reading.liquidMassKilograms), number(reading.liquidMassPercent), components(reading));
}
} // namespace

bool queryPlanet(std::span<char*> arguments) try {
    using namespace planetChecks;
    require(arguments.size() >= 8 && (arguments.size() - 8) % 2 == 0,
            "expected --planet-query <seed> <refinement> <step count> <step> <x meters> <y meters> <z meters>"
            " [--mixing-amplitude <fraction>] [--half-width-meters <meters>]...");
    Configuration configuration{parse<std::uint64_t>(arguments[1]), parse<unsigned>(arguments[2]),
                                parse<std::uint64_t>(arguments[3]), parse<std::uint64_t>(arguments[4])};
    const world::Vector3Double position{parse<double>(arguments[5]), parse<double>(arguments[6]),
                                        parse<double>(arguments[7])};
    std::vector<double> halfWidths;
    for (std::size_t option = 8; option < arguments.size(); option += 2) {
        const std::string_view name = arguments[option];
        const double value = parse<double>(arguments[option + 1]);
        if (name == "--mixing-amplitude") {
            configuration.mixingAmplitude = value;
        } else if (name == "--half-width-meters") {
            require(value > 0, "half width must be positive in meters");
            halfWidths.push_back(value);
        } else {
            throw std::runtime_error(std::format("unknown planet query option '{}'", name));
        }
    }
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
    auto output = std::format(
        R"({{"seed":"{}","surfaceRefinements":{},"pointCount":{},"stepCount":"{}","step":"{}","revision":"{}",)"
        R"("elapsedSeconds":"{}","ageYears":"{}",{})",
        configuration.seed, configuration.surfaceRefinements, fields.extents.size(), time.stepCount, time.step,
        fields.revision, time.elapsedSeconds.str(), planetRun::ageYears(time).str(), measurement(reading));
    if (!halfWidths.empty()) {
        output += std::format(R"(,"mixingAmplitude":{},"initialPointCount":{},"neighborhoods":[)",
                              configuration.mixingAmplitude, status.snapshot->initialPointCount);
        for (const double halfWidth : halfWidths) {
            if (output.back() != '[') {
                output += ',';
            }
            output += neighborhood(directNeighborhood(sample.matter, status.snapshot->material, position, halfWidth));
        }
        output += ']';
    }
    output += '}';
    std::puts(output.c_str());
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09 CPU query failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
