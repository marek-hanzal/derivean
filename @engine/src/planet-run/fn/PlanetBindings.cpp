#include "planet-run/schema/PlanetBindings.hpp"

#include "crustal-tectonics/fn/VerifyTectonicsConservation.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "matter/fn/SpeciesInventoryOperations.hpp"
#include "radial-mechanics/constant/RadialMechanicsConstants.hpp"
#include "thermal-evolution/constant/ThermalEvolutionConstants.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <algorithm>
#include <array>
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
            .tidalEnergyInputJoules = first.tidalEnergyInputJoules + second.tidalEnergyInputJoules,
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
    if (!material || !firstHalfThermalLedger || !secondHalfThermalLedger || !thermalLedger || !radialLedger ||
        !tectonicsLedger || !tectonicSurface || !morphologyMemory || !crustalSurface || !surfaceFlowLedger) {
        return std::unexpected(
            "Planet step did not populate thermal, radial, tectonics, crustal-surface, surface-flow, and "
            "thermodynamic state");
    }
    const auto& beforeFields = *beforeMatter->fields;
    const auto& afterFields = *afterMatter->fields;
    const std::size_t cellCountValue = world::cellCount(afterFields);
    if (cellCountValue != world::cellCount(beforeFields) || material->size() != cellCountValue) {
        return std::unexpected("Planet step columns do not match the candidate material fields");
    }
    if (afterFields.revision != beforeFields.revision + 1U) {
        return std::unexpected("Planet step did not advance material revision by exactly one");
    }

    // Global conserved chemical-family & total mass conservation (|Delta m| / m < 1e-13) across 6-rock reactions,
    // explicitly accounting for any CEB-26 external bolide mass ingress (exact 0.0 when impacts are disabled or zero).
    const auto componentLaws = simulation::thermodynamics::defaultComponentLaws();
    std::array<simulation::matter::ExternalFamilyMassDelta, 4U> externalFamilyMassDeltas{};
    const std::size_t externalFamilyMassDeltaCount =
        simulation::crustalTectonics::collectExternalImpactorFamilyMassDeltas(
            tectonicsLedger->externalImpactorMetallicMassKilograms,
            tectonicsLedger->externalImpactorSilicateMassKilograms,
            tectonicsLedger->externalImpactorVolatileMassKilograms,
            tectonicsLedger->externalImpactorHydrousMassKilograms, externalFamilyMassDeltas);
    if (auto massConservation = simulation::matter::verifyChemicalFamilyMassConservation(
            "Planet step", beforeFields, afterFields, componentLaws,
            simulation::radialMechanics::defaultSpeciesMassConservationRelativeTolerance,
            std::span<const simulation::matter::ExternalFamilyMassDelta>(externalFamilyMassDeltas.data(),
                                                                         externalFamilyMassDeltaCount));
        !massConservation) {
        return std::unexpected(std::move(massConservation.error()));
    }

    // Exact linear momentum conservation (zero drift across every cell).
    if (beforeFields.momentumKilogramMetersPerSecond != afterFields.momentumKilogramMetersPerSecond) {
        return std::unexpected("Planet step violated exact momentum conservation");
    }

    // Coupled internal energy conservation:
    // Delta U == (Q_solar + Q_radiogenic + Q_tidal - Q_emitted) + (Q_settling + W_pressure_volume) +
    //            (Q_convection_viscous + W_tectonics_pressure_volume + Q_external_bolide_shock) + Q_surface_viscous.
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
    const double thermalExpected = thermalLedger->solarEnergyInputJoules + thermalLedger->radiogenicEnergyInputJoules +
                                   thermalLedger->tidalEnergyInputJoules - thermalLedger->radiatedEnergyOutputJoules;
    const double radialExpected =
        radialLedger->gravitationalSettlingHeatingJoules + radialLedger->pressureVolumeWorkJoules;
    const double tectonicsExpected = tectonicsLedger->viscousDissipationEnergyJoules +
                                     tectonicsLedger->pressureVolumeWorkJoules +
                                     tectonicsLedger->externalImpactThermalEnergyJoules;
    const double surfaceFlowExpected = surfaceFlowLedger->viscousDissipationEnergyJoules;
    const double expectedNetChange = thermalExpected + radialExpected + tectonicsExpected + surfaceFlowExpected;
    const double fluxMagnitude =
        std::abs(firstHalfThermalLedger->solarEnergyInputJoules) +
        std::abs(secondHalfThermalLedger->solarEnergyInputJoules) +
        std::abs(firstHalfThermalLedger->radiogenicEnergyInputJoules) +
        std::abs(secondHalfThermalLedger->radiogenicEnergyInputJoules) +
        std::abs(firstHalfThermalLedger->tidalEnergyInputJoules) +
        std::abs(secondHalfThermalLedger->tidalEnergyInputJoules) +
        std::abs(firstHalfThermalLedger->radiatedEnergyOutputJoules) +
        std::abs(secondHalfThermalLedger->radiatedEnergyOutputJoules) +
        std::abs(radialLedger->gravitationalSettlingHeatingJoules) + std::abs(radialLedger->pressureVolumeWorkJoules) +
        std::abs(tectonicsLedger->viscousDissipationEnergyJoules) +
        std::abs(tectonicsLedger->pressureVolumeWorkJoules) +
        std::abs(tectonicsLedger->externalImpactThermalEnergyJoules) + std::abs(surfaceFlowExpected);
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
