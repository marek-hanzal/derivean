#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "radial-mechanics/fn/ApplyBuoyancySettling.hpp"
#include "radial-mechanics/fn/ComputeCellMobility.hpp"
#include "radial-mechanics/fn/ComputeTidalPotential.hpp"
#include "radial-mechanics/fn/SolveHydrostaticEquilibrium.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <map>
#include <utility>
#include <vector>

namespace derivean::simulation::radialMechanics {
namespace {

[[nodiscard]] std::expected<void, std::string> validateConfiguration(
    const RadialMechanicsConfiguration& configuration) {
    if (!std::isfinite(configuration.maximumSettlingFractionPerSubstep) ||
        !(configuration.maximumSettlingFractionPerSubstep > 0.0) ||
        !(configuration.maximumSettlingFractionPerSubstep < 0.5)) {
        return std::unexpected("Maximum settling fraction per substep must lie strictly inside (0, 0.5)");
    }
    if (configuration.maximumSettlingSubsteps == 0U || configuration.maximumHydrostaticIterations == 0U) {
        return std::unexpected("Radial mechanics requires positive substep and iteration caps");
    }
    if (!std::isfinite(configuration.hydrostaticRelativeRadiusTolerance) ||
        !(configuration.hydrostaticRelativeRadiusTolerance > 0.0) ||
        !std::isfinite(configuration.speciesMassConservationRelativeTolerance) ||
        !(configuration.speciesMassConservationRelativeTolerance > 0.0) ||
        !std::isfinite(configuration.energyBalanceRelativeTolerance) ||
        !(configuration.energyBalanceRelativeTolerance > 0.0)) {
        return std::unexpected("Radial mechanics tolerances must be finite and positive");
    }
    return {};
}

[[nodiscard]] std::expected<double, std::string> verifySpeciesMassConservation(
    const world::MaterialFields& beforeFields, const world::MaterialFields& afterFields, double relativeTolerance) {
    std::map<std::uint32_t, world::CompensatedSum> beforeTotals;
    std::map<std::uint32_t, world::CompensatedSum> afterTotals;
    for (const auto& entry : beforeFields.components) {
        world::accumulate(beforeTotals[entry.component], entry.kilograms);
    }
    for (const auto& entry : afterFields.components) {
        world::accumulate(afterTotals[entry.component], entry.kilograms);
    }
    if (beforeTotals.size() != afterTotals.size()) {
        return std::unexpected("Radial mechanics altered the global set of conserved species");
    }

    double maximumRelativeError = 0.0;
    for (const auto& [componentKey, beforeSum] : beforeTotals) {
        const auto found = afterTotals.find(componentKey);
        if (found == afterTotals.end()) {
            return std::unexpected(std::format("Radial mechanics lost conserved species {}", componentKey));
        }
        const double beforeMass = world::combined(beforeSum);
        const double afterMass = world::combined(found->second);
        const double scale = std::max({std::abs(beforeMass), std::abs(afterMass), 1.0});
        const double relativeError = std::abs(afterMass - beforeMass) / scale;
        if (!std::isfinite(relativeError) || relativeError > relativeTolerance) {
            return std::unexpected(
                std::format("Radial mechanics violated mass conservation for species {} (relError {:.3e} > {:.3e})",
                            componentKey, relativeError, relativeTolerance));
        }
        maximumRelativeError = std::max(maximumRelativeError, relativeError);
    }
    return maximumRelativeError;
}

} // namespace

RadialMechanicsConfiguration makeDefaultRadialMechanicsConfiguration() noexcept {
    RadialMechanicsConfiguration configuration{};
    configuration.orbitConfiguration = astronomy::makeInitialOrbitConfiguration();
    return configuration;
}

std::expected<RadialMechanicsResult, std::string> evolveRadialMechanics(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::span<const thermodynamics::ComponentLaw> laws,
    const RadialMechanicsConfiguration& configuration, std::stop_token cancellation, core::WorkQueue* workQueue) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Radial mechanics cancelled");
    }
    if (auto valid = validateConfiguration(configuration); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    const std::size_t totalCells = world::cellCount(fields);
    if (!fields.grid || fields.radialLayerCount == 0U || totalCells == 0U || initialStates.size() != totalCells) {
        return std::unexpected("Radial mechanics requires consistent material fields and initial thermodynamic states");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Radial mechanics requires a positive finite physical interval");
    }

    auto mobilitiesResult = computeCellMobilities(initialStates, laws, workQueue);
    if (!mobilitiesResult) {
        return std::unexpected(std::move(mobilitiesResult.error()));
    }
    std::vector<CellMechanicalMobility> mobilities = std::move(*mobilitiesResult);

    std::vector<double> tidalCoefficients(fields.grid->totalCellCount, 0.0);
    if (configuration.enableTidalPotential) {
        auto computedTides = computeColumnTidalRadialCoefficients(fields, interval, configuration.orbitConfiguration);
        if (!computedTides) {
            return std::unexpected(std::move(computedTides.error()));
        }
        tidalCoefficients = std::move(*computedTides);
    }

    world::MaterialFields workingFields = fields;
    BuoyancySettlingSummary settlingSummary{};

    if (configuration.enableBuoyancySettling) {
        auto settled = applyBuoyancySettling(workingFields, initialStates, mobilities, laws, durationSeconds,
                                             configuration, cancellation, workQueue);
        if (!settled) {
            return std::unexpected(std::move(settled.error()));
        }
        settlingSummary = *settled;
    }

    HydrostaticRelaxationSummary hydrostaticSummary{};
    if (configuration.enableHydrostaticEquilibrium) {
        // Use the pre-settling hydrostatic pressures rather than unrelaxed constant-volume pressure spikes
        // so trapezoidal reversible P dV work integrates along the true hydrostatic equilibrium path.
        auto relaxed = solveHydrostaticEquilibrium(workingFields, initialStates, mobilities, tidalCoefficients, laws,
                                                   configuration, cancellation, workQueue);
        if (!relaxed) {
            return std::unexpected(std::move(relaxed.error()));
        }
        hydrostaticSummary = *relaxed;
    }

    if (auto validFields = world::validateMaterialFields(workingFields); !validFields) {
        return std::unexpected("Radial mechanics produced invalid material fields: " + validFields.error());
    }

    std::vector<thermodynamics::ThermodynamicState> finalStates;
    if (settlingSummary.massTransferred || configuration.enableHydrostaticEquilibrium) {
        auto recoveredFinal = thermodynamics::recoverMaterialStates(workingFields, laws, workQueue);
        if (!recoveredFinal) {
            return std::unexpected(std::format("Radial mechanics final EOS recovery failed: {}",
                                               recoveredFinal.error().materialError.reason));
        }
        finalStates = std::move(*recoveredFinal);
    } else {
        finalStates.assign(initialStates.begin(), initialStates.end());
    }

    auto speciesError =
        verifySpeciesMassConservation(fields, workingFields, configuration.speciesMassConservationRelativeTolerance);
    if (!speciesError) {
        return std::unexpected(std::move(speciesError.error()));
    }

    world::CompensatedSum netEnergyChangeSum{};
    world::CompensatedSum energyMagnitudeSum{};
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        const double beforeEnergy = fields.internalEnergyJoules[cellIndex];
        const double afterEnergy = workingFields.internalEnergyJoules[cellIndex];
        world::accumulate(netEnergyChangeSum, afterEnergy - beforeEnergy);
        world::accumulate(energyMagnitudeSum, std::max(std::abs(beforeEnergy), std::abs(afterEnergy)));
    }
    const double netInternalEnergyChange = world::combined(netEnergyChangeSum);
    const double expectedInternalEnergyChange =
        settlingSummary.gravitationalHeatingJoules + hydrostaticSummary.pressureVolumeWorkJoules;
    const double balanceResidual = netInternalEnergyChange - expectedInternalEnergyChange;
    const double energyScale = std::max({std::abs(netInternalEnergyChange), std::abs(expectedInternalEnergyChange),
                                         std::abs(settlingSummary.gravitationalHeatingJoules),
                                         std::abs(hydrostaticSummary.pressureVolumeWorkJoules), 1.0});
    const double roundingBound = 64.0 * std::numeric_limits<double>::epsilon() * world::combined(energyMagnitudeSum);
    const double tolerance = configuration.energyBalanceRelativeTolerance * energyScale + roundingBound;
    if (!std::isfinite(balanceResidual) || std::abs(balanceResidual) > tolerance) {
        return std::unexpected(
            std::format("Radial mechanics failed energy balance check (residual {:.3e} J > tolerance {:.3e} J)",
                        balanceResidual, tolerance));
    }

    const RadialMechanicsLedger ledger{
        .gravitationalSettlingHeatingJoules = settlingSummary.gravitationalHeatingJoules,
        .pressureVolumeWorkJoules = hydrostaticSummary.pressureVolumeWorkJoules,
        .advectionEnergyResidualJoules = settlingSummary.advectionEnergyResidualJoules,
        .netInternalEnergyChangeJoules = netInternalEnergyChange,
        .balanceResidualJoules = balanceResidual,
        .totalSettledMassKilograms = settlingSummary.totalSettledMassKilograms,
        .maximumSpeciesMassRelativeError = *speciesError,
        .meanSurfaceRadiusBeforeMeters = hydrostaticSummary.meanSurfaceRadiusBeforeMeters,
        .meanSurfaceRadiusAfterMeters = hydrostaticSummary.meanSurfaceRadiusAfterMeters,
        .maximumSurfaceDisplacementMeters = hydrostaticSummary.maximumSurfaceDisplacementMeters,
        .settlingSubstepCount = settlingSummary.substepCount,
        .hydrostaticIterations = hydrostaticSummary.iterationCount,
        .pressureCeilingClampCount = hydrostaticSummary.pressureCeilingClampCount,
        .gravityFloorClampCount = hydrostaticSummary.gravityFloorClampCount,
        .adiabaticEnergyFloorClampCount = hydrostaticSummary.adiabaticEnergyFloorClampCount,
    };

    return RadialMechanicsResult{std::move(workingFields), std::move(finalStates), ledger};
}

std::expected<RadialMechanicsResult, std::string> evolveRadialMechanics(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::stop_token cancellation, core::WorkQueue* workQueue) {
    return evolveRadialMechanics(fields, initialStates, interval, thermodynamics::defaultComponentLaws(),
                                 makeDefaultRadialMechanicsConfiguration(), std::move(cancellation), workQueue);
}

} // namespace derivean::simulation::radialMechanics
