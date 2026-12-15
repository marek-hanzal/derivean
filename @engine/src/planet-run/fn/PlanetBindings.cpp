#include "planet-run/schema/PlanetBindings.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermal-evolution/constant/ThermalEvolutionConstants.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <utility>

namespace derivean::engine::planetRun {

std::expected<void, std::string> PlanetBindings::validateFrame(const simulation::time::PhysicalInterval& interval,
                                                               const std::vector<execution::Activation>& roots) const {
    if (!(interval.durationSeconds > simulation::time::ExactSeconds{0})) {
        return std::unexpected("Planet step requires a positive physical duration");
    }
    if (roots.size() != 1U) {
        return std::unexpected("Planet step requires a single root activation");
    }
    return {};
}

std::expected<void, std::string> PlanetBindings::validateBase(const world::MatterView& base) const {
    if (!base || !base->fields || world::cellCount(*base->fields) == 0U) {
        return std::unexpected("Planet step requires nonempty committed matter");
    }
    if (base->fields->revision == std::numeric_limits<std::uint64_t>::max()) {
        return std::unexpected("Matter revision exhausted");
    }
    if (!initialMaterial || initialMaterial->size() != world::cellCount(*base->fields)) {
        return std::unexpected("Planet step requires matching initial thermodynamic states");
    }
    return {};
}

std::expected<void, std::string> PlanetBindings::validatePlanetStep(const world::MatterView& beforeMatter,
                                                                    const world::MatterView& afterMatter) const {
    if (!beforeMatter || !beforeMatter->fields || !afterMatter || !afterMatter->fields) {
        return std::unexpected("Planet step lost its material inventory");
    }
    if (!material || !mechanics || !mechanics->field || !thermalLedger) {
        return std::unexpected("Planet step did not populate thermal, thermodynamic, and gravitational state");
    }
    const auto& beforeFields = *beforeMatter->fields;
    const auto& afterFields = *afterMatter->fields;
    const std::size_t cellCountValue = world::cellCount(afterFields);
    if (cellCountValue != world::cellCount(beforeFields) || material->size() != cellCountValue ||
        mechanics->volumes.size() != cellCountValue || mechanics->field->fields != afterMatter->fields) {
        return std::unexpected("Planet step columns do not match the candidate material fields");
    }
    if (afterFields.revision != beforeFields.revision + 1U) {
        return std::unexpected("Planet step did not advance material revision by exactly one");
    }

    // Exact mass conservation (zero drift across every conserved component entry).
    if (beforeFields.componentOffsets != afterFields.componentOffsets ||
        beforeFields.components.size() != afterFields.components.size()) {
        return std::unexpected("Planet thermal step altered conserved component structure");
    }
    for (std::size_t entryIndex = 0U; entryIndex < beforeFields.components.size(); ++entryIndex) {
        const auto& beforeComponent = beforeFields.components[entryIndex];
        const auto& afterComponent = afterFields.components[entryIndex];
        if (beforeComponent.component != afterComponent.component ||
            beforeComponent.kilograms != afterComponent.kilograms) {
            return std::unexpected("Planet thermal step violated exact component mass conservation");
        }
    }

    // Exact linear momentum conservation (zero drift across every cell).
    if (beforeFields.momentumKilogramMetersPerSecond != afterFields.momentumKilogramMetersPerSecond) {
        return std::unexpected("Planet thermal step violated exact momentum conservation");
    }

    // Thermal energy conservation: |Delta U - (Q_solar + Q_radiogenic - Q_emitted)| <= justified tolerance.
    world::CompensatedSum actualNetChangeSum{};
    world::CompensatedSum energyMagnitudeSum{};
    for (std::size_t cellIndex = 0U; cellIndex < cellCountValue; ++cellIndex) {
        const double beforeEnergy = beforeFields.internalEnergyJoules[cellIndex];
        const double afterEnergy = afterFields.internalEnergyJoules[cellIndex];
        if (!std::isfinite(afterEnergy) || !(afterEnergy > 0.0)) {
            return std::unexpected("Planet thermal step produced invalid internal energy");
        }
        world::accumulate(actualNetChangeSum, afterEnergy - beforeEnergy);
        world::accumulate(energyMagnitudeSum, std::max(std::abs(beforeEnergy), std::abs(afterEnergy)));
    }
    const double actualNetChange = world::combined(actualNetChangeSum);
    const double expectedNetChange = thermalLedger->solarEnergyInputJoules +
                                     thermalLedger->radiogenicEnergyInputJoules -
                                     thermalLedger->radiatedEnergyOutputJoules;
    const double fluxMagnitude = std::abs(thermalLedger->solarEnergyInputJoules) +
                                 std::abs(thermalLedger->radiogenicEnergyInputJoules) +
                                 std::abs(thermalLedger->radiatedEnergyOutputJoules);
    const double energyScale = std::max({std::abs(actualNetChange), std::abs(expectedNetChange), fluxMagnitude, 1.0});
    const double storageRoundingBound =
        64.0 * std::numeric_limits<double>::epsilon() * world::combined(energyMagnitudeSum);
    const double tolerance =
        simulation::thermalEvolution::defaultEnergyBalanceRelativeTolerance * energyScale + storageRoundingBound;
    const double discrepancy = std::abs(actualNetChange - expectedNetChange);
    if (!std::isfinite(discrepancy) || discrepancy > tolerance ||
        std::abs(thermalLedger->balanceResidualJoules) > tolerance) {
        return std::unexpected(
            std::format("Planet thermal step failed energy balance check (residual {:.3e} J > tolerance {:.3e} J)",
                        discrepancy, tolerance));
    }
    return {};
}

std::expected<world::MatterView, std::string> PlanetBindings::preparePublication(
    const world::MatterView& base, const world::MatterView& candidate, execution::ExecutionCounts& counts) const {
    if (cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }
    if (!base || !base->fields || !candidate || !candidate->fields) {
        return std::unexpected("Planet publication requires valid material endpoints");
    }
    if (candidate->fields != base->fields && candidate->fields->revision == base->fields->revision + 1U) {
        return candidate;
    }
    auto fields = std::make_shared<world::MaterialFields>(*candidate->fields);
    fields->revision = base->fields->revision + 1U;
    counts.copiedFieldBytes += world::cellCount(*fields) * sizeof(double) * 6U;
    return std::make_shared<const world::MatterSnapshot>(
        world::MatterSnapshot{std::move(fields), candidate->grid, candidate->surfaceBvh, candidate->reference});
}

} // namespace derivean::engine::planetRun
