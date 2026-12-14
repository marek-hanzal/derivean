#pragma once
#include "gravity-scaling/ScalingChecks.hpp"
#include <chrono>
#include <ctime>
#include <iomanip>

namespace derivean::simulation::test::gravityScaling {
template <typename Function> auto measure(std::string_view operation, unsigned repetitions, Function function) {
    const auto start = std::chrono::steady_clock::now();
    const auto initialProcessorTime = std::clock();
    for (unsigned iteration = 1; iteration < repetitions; ++iteration) {
        function();
    }
    auto result = function();
    const auto finalProcessorTime = std::clock();
    const auto elapsed = std::chrono::steady_clock::now() - start;
    if (initialProcessorTime < 0 || finalProcessorTime < initialProcessorTime) {
        throw std::runtime_error("Process CPU clock unavailable");
    }
    std::cout << operation << " samples=" << repetitions
              << " wallSeconds=" << std::chrono::duration<double>(elapsed).count() / repetitions << " processorSeconds="
              << static_cast<double>(finalProcessorTime - initialProcessorTime) / CLOCKS_PER_SEC / repetitions << '\n';
    return result;
}

inline gravity::GravityView measureAssembly(const world::MatterView& matter) {
    const auto count = matter->fields->extents.size();
    std::cout << "volumes=" << count << " distinctPairs=" << count * (count - 1) / 2
              << " materialBytes=" << materialStorageBytes(*matter->fields)
              << " indexBytes=" << indexStorageBytes(*matter) << '\n';
    const auto assemble = [&] {
        return checked(gravity::assembleGravityField(matter->fields));
    };
    assemble();
    auto field = measure("assembly", 1000, assemble);
    const auto probe = [&] {
        return checked(gravityAt(field, probeMeters));
    };
    probe();
    const auto observation = measure("probe", 200, probe);
    std::cout << "massKilograms=" << massKilograms(field)
              << " potentialJoulesPerKilogram=" << observation.potentialJoulesPerKilogram
              << " accelerationMetersPerSecondSquared="
              << computeVectorLength(observation.accelerationMetersPerSecondSquared) << '\n';
    return field;
}

inline GravityMechanics measureProduction(const gravity::GravityView& field) {
    auto result = measure("production", 1, [&] {
        return checked(gravityMechanics(field));
    });
    checkBalance(result, field);
    return result;
}
} // namespace derivean::simulation::test::gravityScaling
