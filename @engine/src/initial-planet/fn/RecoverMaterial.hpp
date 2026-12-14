#pragma once
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "thermodynamic-graph/fn/PointThermodynamics.hpp"
#include "thermodynamic-graph/fn/UniformThermodynamicInput.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <array>
#include <expected>
#include <format>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::initialPlanet {
// S01 has already validated the columns. Neither the shell state nor a previous point supplies an initial guess.
[[nodiscard]] inline std::expected<std::vector<simulation::thermodynamics::ThermodynamicState>, std::string>
recoverMaterial(const world::MaterialFields& fields, std::span<const std::size_t> layerByPoint, auto& queue) {
    namespace thermodynamics = simulation::thermodynamics;
    if (simulation::thermal::hasThermodynamicFieldGradients(fields.fieldGradients)) {
        return std::unexpected("S04 recovery requires uniform component and internal energy densities");
    }
    const auto count = fields.extents.size();
    if (count == 0 || count != layerByPoint.size()) {
        return std::unexpected("Incomplete S01 points or shell mapping at S04 recovery");
    }

    const std::array laws{thermodynamics::ironLaw(), thermodynamics::forsteriteLaw()};
    std::vector<thermodynamics::ThermodynamicState> states(count);
    std::vector<std::string> errors(count);
    queue.runBatch(count, [&](std::size_t point) {
        const auto components = world::pointComponents(fields, point);
        const auto volume = world::materialVolumeCubicMeters(fields.extents[point]);
        const auto energy = fields.internalEnergyJoules[point];
        auto state = thermodynamics::recoverFromVolumeAndEnergy(components, laws, volume, energy);
        if (!state || state->purpose != thermodynamics::EvaluationPurpose::occupiedVolume ||
            state->volumeCubicMeters != volume || state->internalEnergyJoules != energy) {
            errors[point] = std::format("S04 shell {} {}. {}", layerByPoint[point],
                                        simulation::thermal::describePoint(point, components, volume, energy),
                                        state ? "Inconsistent occupied state" : state.error().reason);
            return;
        }
        states[point] = std::move(*state);
    });
    // Report the first failing physical point even when another worker finished earlier.
    for (auto& reason : errors) {
        if (!reason.empty()) {
            return std::unexpected(std::move(reason));
        }
    }
    return states;
}
} // namespace derivean::engine::initialPlanet
