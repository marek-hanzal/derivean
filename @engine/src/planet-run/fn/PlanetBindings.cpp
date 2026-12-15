#include "planet-run/schema/PlanetBindings.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "radial-mechanics/constant/RadialMechanicsConstants.hpp"
#include "thermal-evolution/constant/ThermalEvolutionConstants.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <map>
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

void PlanetBindings::refreshCombinedThermalLedger() {
    if (!firstHalfThermalLedger || !secondHalfThermalLedger) {
        return;
    }
    const auto& first = *firstHalfThermalLedger;
    const auto& second = *secondHalfThermalLedger;
    thermalLedger = std::make_shared<const simulation::thermalEvolution::ThermalEnergyLedger>(
        simulation::thermalEvolution::ThermalEnergyLedger{
            .initialTotalInternalEnergyJoules = first.initialTotalInternalEnergyJoules,
            .finalTotalInternalEnergyJoules = second.finalTotalInternalEnergyJoules,
            .solarEnergyInputJoules = first.solarEnergyInputJoules + second.solarEnergyInputJoules,
            .radiogenicEnergyInputJoules = first.radiogenicEnergyInputJoules + second.radiogenicEnergyInputJoules,
            .radiatedEnergyOutputJoules = first.radiatedEnergyOutputJoules + second.radiatedEnergyOutputJoules,
            .internalConductionResidualJoules =
                first.internalConductionResidualJoules + second.internalConductionResidualJoules,
            .netInternalEnergyChangeJoules = first.netInternalEnergyChangeJoules + second.netInternalEnergyChangeJoules,
            .algebraicFluxResidualJoules = first.algebraicFluxResidualJoules + second.algebraicFluxResidualJoules,
            .balanceResidualJoules = first.balanceResidualJoules + second.balanceResidualJoules,
            .substepCount = first.substepCount + second.substepCount,
            .totalNewtonIterations = first.totalNewtonIterations + second.totalNewtonIterations,
            .totalLinearIterations = first.totalLinearIterations + second.totalLinearIterations,
        });
}

std::expected<void, std::string> PlanetBindings::validatePlanetStep(const world::MatterView& beforeMatter,
                                                                    const world::MatterView& afterMatter) const {
    if (!beforeMatter || !beforeMatter->fields || !afterMatter || !afterMatter->fields) {
        return std::unexpected("Planet step lost its material inventory");
    }
    if (!material || !mechanics || !mechanics->field || !firstHalfThermalLedger || !secondHalfThermalLedger ||
        !thermalLedger || !radialLedger || !tectonicsLedger || !tectonicSurface || !morphologyMemory ||
        !surfaceFlowLedger) {
        return std::unexpected(
            "Planet step did not populate thermal, radial, tectonics, surface-flow, thermodynamic, and gravity state");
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

    // Global per-species mass conservation across all conserved constituents (|Delta m_c| / m_c < 1e-13).
    std::map<std::uint32_t, world::CompensatedSum> beforeSpeciesMasses;
    std::map<std::uint32_t, world::CompensatedSum> afterSpeciesMasses;
    for (const auto& entry : beforeFields.components) {
        world::accumulate(beforeSpeciesMasses[entry.component], entry.kilograms);
    }
    for (const auto& entry : afterFields.components) {
        world::accumulate(afterSpeciesMasses[entry.component], entry.kilograms);
    }
    if (beforeSpeciesMasses.size() != afterSpeciesMasses.size()) {
        return std::unexpected("Planet step altered conserved species set");
    }
    for (const auto& [componentKey, beforeSum] : beforeSpeciesMasses) {
        const auto found = afterSpeciesMasses.find(componentKey);
        if (found == afterSpeciesMasses.end()) {
            return std::unexpected(std::format("Planet step lost conserved species {}", componentKey));
        }
        const double beforeMass = world::combined(beforeSum);
        const double afterMass = world::combined(found->second);
        const double massScale = std::max({std::abs(beforeMass), std::abs(afterMass), 1.0});
        const double relativeError = std::abs(afterMass - beforeMass) / massScale;
        if (!std::isfinite(relativeError) ||
            relativeError > simulation::radialMechanics::defaultSpeciesMassConservationRelativeTolerance) {
            return std::unexpected(std::format("Planet step violated species {} mass conservation (relError {:.3e})",
                                               componentKey, relativeError));
        }
    }

    // Exact linear momentum conservation (zero drift across every cell).
    if (beforeFields.momentumKilogramMetersPerSecond != afterFields.momentumKilogramMetersPerSecond) {
        return std::unexpected("Planet step violated exact momentum conservation");
    }

    // Coupled internal energy conservation:
    // Delta U == (Q_solar + Q_radiogenic - Q_emitted) + (Q_settling + W_pressure_volume) +
    //            (Q_convection_viscous + W_tectonics_pressure_volume) + Q_surface_viscous.
    world::CompensatedSum actualNetChangeSum{};
    world::CompensatedSum energyMagnitudeSum{};
    for (std::size_t cellIndex = 0U; cellIndex < cellCountValue; ++cellIndex) {
        const double beforeEnergy = beforeFields.internalEnergyJoules[cellIndex];
        const double afterEnergy = afterFields.internalEnergyJoules[cellIndex];
        if (!std::isfinite(afterEnergy) || !(afterEnergy > 0.0)) {
            return std::unexpected("Planet step produced invalid internal energy");
        }
        world::accumulate(actualNetChangeSum, afterEnergy - beforeEnergy);
        world::accumulate(energyMagnitudeSum, std::max(std::abs(beforeEnergy), std::abs(afterEnergy)));
    }
    const double actualNetChange = world::combined(actualNetChangeSum);
    const double thermalExpected = thermalLedger->solarEnergyInputJoules + thermalLedger->radiogenicEnergyInputJoules -
                                   thermalLedger->radiatedEnergyOutputJoules;
    const double radialExpected =
        radialLedger->gravitationalSettlingHeatingJoules + radialLedger->pressureVolumeWorkJoules;
    const double tectonicsExpected =
        tectonicsLedger->viscousDissipationEnergyJoules + tectonicsLedger->pressureVolumeWorkJoules;
    const double surfaceFlowExpected = surfaceFlowLedger->viscousDissipationEnergyJoules;
    const double expectedNetChange = thermalExpected + radialExpected + tectonicsExpected + surfaceFlowExpected;
    const double fluxMagnitude = std::abs(firstHalfThermalLedger->solarEnergyInputJoules) +
                                 std::abs(secondHalfThermalLedger->solarEnergyInputJoules) +
                                 std::abs(firstHalfThermalLedger->radiogenicEnergyInputJoules) +
                                 std::abs(secondHalfThermalLedger->radiogenicEnergyInputJoules) +
                                 std::abs(firstHalfThermalLedger->radiatedEnergyOutputJoules) +
                                 std::abs(secondHalfThermalLedger->radiatedEnergyOutputJoules) +
                                 std::abs(radialLedger->gravitationalSettlingHeatingJoules) +
                                 std::abs(radialLedger->pressureVolumeWorkJoules) +
                                 std::abs(tectonicsLedger->viscousDissipationEnergyJoules) +
                                 std::abs(tectonicsLedger->pressureVolumeWorkJoules) + std::abs(surfaceFlowExpected);
    const double energyScale = std::max({std::abs(actualNetChange), std::abs(expectedNetChange), fluxMagnitude, 1.0});
    const double storageRoundingBound =
        64.0 * std::numeric_limits<double>::epsilon() * world::combined(energyMagnitudeSum);
    const double tolerance =
        simulation::thermalEvolution::defaultEnergyBalanceRelativeTolerance * energyScale + storageRoundingBound;
    const double discrepancy = std::abs(actualNetChange - expectedNetChange);
    // Verify each Strang half-step thermal balance separately before combined full-interval check
    // so opposite-sign subinterval residuals can never cancel.
    if (!std::isfinite(discrepancy) || discrepancy > tolerance ||
        std::abs(firstHalfThermalLedger->balanceResidualJoules) > tolerance ||
        std::abs(secondHalfThermalLedger->balanceResidualJoules) > tolerance ||
        std::abs(thermalLedger->balanceResidualJoules) > tolerance ||
        std::abs(radialLedger->balanceResidualJoules) > tolerance ||
        std::abs(tectonicsLedger->balanceResidualJoules) > tolerance) {
        return std::unexpected(
            std::format("Planet step failed coupled energy balance check (residual {:.3e} J > tolerance {:.3e} J)",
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
    const bool geometryChanged = candidate->fields->coreInnerRadiusMeters != base->fields->coreInnerRadiusMeters ||
                                 candidate->fields->surfaceRadiusMeters != base->fields->surfaceRadiusMeters;
    if (!geometryChanged && candidate->fields != base->fields &&
        candidate->fields->revision == base->fields->revision + 1U) {
        return candidate;
    }
    world::MaterialFields fields = *candidate->fields;
    fields.revision = base->fields->revision + 1U;
    counts.copiedFieldBytes += world::cellCount(fields) * sizeof(double) * 6U;
    return world::makeMatterView(std::move(fields));
}

} // namespace derivean::engine::planetRun
