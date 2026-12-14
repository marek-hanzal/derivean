#include "initial-mixing-material/fn/Material.hpp"
#include "initial-mixing-exchange/schema/Allocation.hpp"
#include "initial-mixing-material/schema/MaterialTotals.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <stdexcept>
#include <string_view>

namespace derivean::simulation::initialMixing {
namespace {
using thermodynamics::forsteriteComponent;
using thermodynamics::ironComponent;
using thermodynamics::ThermodynamicState;

bool complete(const world::MaterialFields& fields) {
    const auto count = fields.extents.size();
    const auto& offsets = fields.componentOffsets;
    return count > 0 && count <= std::numeric_limits<std::uint32_t>::max() &&
           fields.internalEnergyJoules.size() == count && fields.momentumKilogramMetersPerSecond.size() == count &&
           offsets.size() == count + 1 && offsets.front() == 0 && offsets.back() == fields.components.size() &&
           std::ranges::is_sorted(offsets);
}

std::expected<Allocation, std::string> readPoint(const world::MaterialFields& fields, std::size_t point) {
    Allocation result{0, 0, fields.internalEnergyJoules[point]};
    std::uint32_t previous = 0;
    for (const auto& [key, kilograms] : world::pointComponents(fields, point)) {
        if ((key != ironComponent && key != forsteriteComponent) || key <= previous || !std::isfinite(kilograms) ||
            kilograms < 0) {
            return std::unexpected(std::format("Point {} has invalid dry component {} at {} kg after key {}", point,
                                               key, kilograms, previous));
        }
        previous = key;
        (key == ironComponent ? result.ironKilograms : result.silicateKilograms) = kilograms;
    }
    const auto momentum = fields.momentumKilogramMetersPerSecond[point];
    if (momentum != world::Vector3Double{}) {
        return std::unexpected(std::format("Point {} must be at rest, got ({}, {}, {}) kg m/s", point,
                                           momentum.coordinateX, momentum.coordinateY, momentum.coordinateZ));
    }
    const double mass = result.ironKilograms + result.silicateKilograms;
    if (!(mass > 0 && std::isfinite(mass) && std::isfinite(result.internalEnergyJoules))) {
        return std::unexpected(std::format("Point {} has {} kg and {} J", point, mass, result.internalEnergyJoules));
    }
    return result;
}

std::expected<Inventory, std::string> source(const world::MaterialFields& fields, std::uint32_t point,
                                             const ThermodynamicState& state) {
    const auto amounts = readPoint(fields, point);
    if (!amounts) {
        return std::unexpected(amounts.error());
    }
    const auto properties = world::pointProperties(fields, point);
    if (state.purpose != thermodynamics::EvaluationPurpose::occupiedVolume ||
        !(state.pressurePascals > 0 && std::isfinite(state.pressurePascals) && state.temperatureKelvin > 0 &&
          std::isfinite(state.temperatureKelvin) && state.densityKilogramsPerCubicMeter > 0 &&
          std::isfinite(state.densityKilogramsPerCubicMeter)) ||
        state.volumeCubicMeters != properties.volumeCubicMeters ||
        state.densityKilogramsPerCubicMeter != properties.densityKilogramsPerCubicMeter ||
        state.internalEnergyJoules != amounts->internalEnergyJoules) {
        return std::unexpected(std::format("Point {} requires occupied S04 at {} m³, {} kg/m³, {} J, got {} Pa, "
                                           "{} K, {} m³, {} kg/m³, {} J",
                                           point, properties.volumeCubicMeters,
                                           properties.densityKilogramsPerCubicMeter, amounts->internalEnergyJoules,
                                           state.pressurePascals, state.temperatureKelvin, state.volumeCubicMeters,
                                           state.densityKilogramsPerCubicMeter, state.internalEnergyJoules));
    }

    Inventory result{amounts->ironKilograms, amounts->silicateKilograms, amounts->internalEnergyJoules, 0, 0};
    std::size_t index = 0;
    for (const auto& [key, kilograms] : world::pointComponents(fields, point)) {
        if (kilograms == 0) {
            continue;
        }
        if (index >= state.components.size() || state.components[index].component != key) {
            return std::unexpected(std::format("Point {} lacks S04 component {} at {} kg", point, key, kilograms));
        }
        const auto& phases = state.components[index++];
        const double mass = phases.solidMassKilograms + phases.liquidMassKilograms;
        const double energy = phases.specificInternalEnergyJoulesPerKilogram;
        if (!(phases.solidMassKilograms >= 0 && phases.liquidMassKilograms >= 0 && std::isfinite(kilograms * energy) &&
              std::abs(mass - kilograms) <= 2 * std::numeric_limits<double>::epsilon() * kilograms)) {
            return std::unexpected(std::format("Point {} component {} at {} kg has S04 phases {} and {} kg, {} J/kg",
                                               point, key, kilograms, phases.solidMassKilograms,
                                               phases.liquidMassKilograms, energy));
        }
        // S04 has selected the coexisting endpoints, even for transitions between two solids.
        (key == ironComponent ? result.ironJoulesPerKilogram : result.silicateJoulesPerKilogram) = energy;
    }
    if (index != state.components.size()) {
        return std::unexpected(
            std::format("Point {} has an extra S04 component {}", point, state.components[index].component));
    }
    return result;
}

void add(MaterialTotals& totals, Allocation amounts) {
    world::accumulate(totals.ironKilograms, amounts.ironKilograms);
    world::accumulate(totals.silicateKilograms, amounts.silicateKilograms);
    world::accumulate(totals.internalEnergyJoules, amounts.internalEnergyJoules);
    world::accumulate(totals.absoluteEnergyJoules, std::abs(amounts.internalEnergyJoules));
}

std::expected<void, std::string> compare(std::string_view quantity, std::string_view unit, double before, double after,
                                         double scale) {
    constexpr double relativeTolerance = 16 * std::numeric_limits<double>::epsilon();
    const double tolerance = relativeTolerance * scale;
    if (!(std::isfinite(scale) && std::abs(after - before) <= tolerance)) {
        return std::unexpected(std::format("Total {} changed from {} to {} {}, tolerance {} {}", quantity, before,
                                           after, unit, tolerance, unit));
    }
    return {};
}
} // namespace

std::expected<std::vector<Inventory>, std::string> inventories(const world::MaterialFields& fields,
                                                               std::span<const ThermodynamicState> states) try {
    if (world::hasMaterialFieldGradients(fields)) {
        return std::unexpected("S08 inventory requires homogeneous matter at rest within every tetrahedron");
    }
    if (!complete(fields) || states.size() != fields.extents.size()) {
        return std::unexpected(std::format("Incomplete S01 columns or S04 sources, {} points and {} states",
                                           fields.extents.size(), states.size()));
    }
    std::vector<Inventory> result;
    result.reserve(states.size());
    for (std::uint32_t point = 0; point < states.size(); ++point) {
        auto inventory = source(fields, point, states[point]);
        if (!inventory) {
            return std::unexpected(std::move(inventory.error()));
        }
        result.push_back(*inventory);
    }
    return result;
} catch (const std::bad_alloc&) {
    return std::unexpected("Source inventory allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("Source inventory exceeds storage capacity");
}

std::expected<void, std::string> verify(const world::MaterialFields& before, const world::MaterialFields& after) {
    if (world::hasMaterialFieldGradients(before) || world::hasMaterialFieldGradients(after)) {
        return std::unexpected("S08 cannot verify exchanges involving matter with spatial gradients");
    }
    if (!complete(before) || !complete(after) || before.extents.size() != after.extents.size()) {
        return std::unexpected(std::format("Incomplete S01 columns or changed point count, {} before and {} after",
                                           before.extents.size(), after.extents.size()));
    }
    MaterialTotals original;
    MaterialTotals settled;
    for (std::uint32_t point = 0; point < before.extents.size(); ++point) {
        const auto input = readPoint(before, point);
        const auto output = readPoint(after, point);
        if (!input || !output) {
            return std::unexpected(!input ? "Before mixing: " + input.error() : "After mixing: " + output.error());
        }
        if (before.extents[point].cornersMeters != after.extents[point].cornersMeters) {
            return std::unexpected(std::format("Point {} changed tetrahedron corner positions in meters", point));
        }
        const auto initial = world::pointProperties(before, point);
        const auto final = world::pointProperties(after, point);
        if (initial.massKilograms != final.massKilograms ||
            initial.densityKilogramsPerCubicMeter != final.densityKilogramsPerCubicMeter ||
            !(initial.densityKilogramsPerCubicMeter > 0 && std::isfinite(initial.densityKilogramsPerCubicMeter))) {
            return std::unexpected(std::format("Point {} changed from {} kg, {} kg/m³ to {} kg, {} kg/m³", point,
                                               initial.massKilograms, initial.densityKilogramsPerCubicMeter,
                                               final.massKilograms, final.densityKilogramsPerCubicMeter));
        }
        add(original, *input);
        add(settled, *output);
    }
    const double iron = world::combined(original.ironKilograms);
    const double silicate = world::combined(original.silicateKilograms);
    if (auto match = compare("Fe", "kg", iron, world::combined(settled.ironKilograms), iron); !match) {
        return match;
    }
    if (auto match = compare("Mg2SiO4", "kg", silicate, world::combined(settled.silicateKilograms), silicate); !match) {
        return match;
    }
    // Signed energies may cancel inside a point before or after a transfer.
    const double inputScale = world::combined(original.absoluteEnergyJoules);
    const double outputScale = world::combined(settled.absoluteEnergyJoules);
    if (!std::isfinite(inputScale) || !std::isfinite(outputScale)) {
        return std::unexpected(
            std::format("Unrepresentable absolute energy totals of {} J and {} J", inputScale, outputScale));
    }
    return compare("internal energy", "J", world::combined(original.internalEnergyJoules),
                   world::combined(settled.internalEnergyJoules), std::max(inputScale, outputScale));
}
} // namespace derivean::simulation::initialMixing
