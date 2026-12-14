#pragma once
#include "hydrostatic/fn/Radial.hpp"
#include <format>
#include <stdexcept>

namespace derivean::simulation::test {
inline hydrostatic::RadialSolution controlSolution(hydrostatic::RadialInput input) {
    const auto estimate = input.initialCentralPressurePascals;
    auto result = hydrostatic::solveRadial(std::move(input));
    if (!result) {
        const auto& error = result.error();
        throw std::runtime_error(std::format("Estimate {} Pa, q=[{},{}], {} Pa, {} K after {} iterations: {}", estimate,
                                             error.innerMassFraction, error.outerMassFraction, error.pressurePascals,
                                             error.temperatureKelvin, error.diagnostics.iterations, error.reason));
    }
    if (result->shells.empty()) {
        throw std::runtime_error("Successful radial solution contains no material");
    }
    return std::move(*result);
}
} // namespace derivean::simulation::test
