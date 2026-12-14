#include "hydrostatic-graph/fn/VerifyProjection.hpp"
#include "hydrostatic-geometry/constant/LayerVolumeTolerance.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "hydrostatic/fn/PhaseBranches.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <cmath>
#include <format>

namespace derivean::simulation::hydrostatic::binding {
std::string shellLocation(const RadialShell& shell) {
    return std::format("q=[{:.17g}, {:.17g}], {:.17g} Pa, {:.17g} K", shell.innerMassFraction, shell.outerMassFraction,
                       shell.pressurePascals, shell.temperatureKelvin);
}

namespace {
using thermodynamics::ThermodynamicState;

std::expected<ThermodynamicState, std::string> expectedShell(const RadialShell& shell, const RadialLayer& layer) {
    const double kilograms = world::componentMassKilograms(shell.components);
    if (!layer.specificEntropyJoulesPerKilogramKelvin && shell.temperatureKelvin != layer.temperatureKelvin) {
        return std::unexpected(std::format("Shell differs from prescribed {:.17g} K at {}", layer.temperatureKelvin,
                                           shellLocation(shell)));
    }
    auto state = evaluateMaterialState(shellRequest(shell, layer));
    if (!state) {
        return std::unexpected(state.error().reason + " at " + shellLocation(shell));
    }
    if (shell.temperatureKelvin != state->temperatureKelvin) {
        return std::unexpected(
            std::format("Shell differs from S04 {:.17g} K at {}", state->temperatureKelvin, shellLocation(shell)));
    }
    // Repeat the exact extensive -> specific -> extensive conversion at the material boundary.
    if (shell.volumeCubicMeters != kilograms * (state->volumeCubicMeters / kilograms) ||
        shell.internalEnergyJoules != kilograms * (state->internalEnergyJoules / kilograms)) {
        return std::unexpected(
            std::format("Shell volume {:.17g} m³ or energy {:.17g} J differs from S04 {:.17g} m³, {:.17g} J at {}",
                        shell.volumeCubicMeters, shell.internalEnergyJoules, state->volumeCubicMeters,
                        state->internalEnergyJoules, shellLocation(shell)));
    }
    return std::move(*state);
}

} // namespace

std::string compareRecoveredPoint(const world::MaterialFields& fields, const world::PointProperties& properties,
                                  const ThermodynamicState& actual,
                                  std::span<const world::ComponentMass> sourceComponents,
                                  const ThermodynamicState& expected, double share, double expectedEnergyJoules) {
    const auto point = properties.point;
    const auto components = world::pointComponents(fields, point);
    const double volumeCubicMeters = properties.volumeCubicMeters;
    if (components.size() != sourceComponents.size() || actual.components.size() != components.size() ||
        expected.components.size() != components.size() ||
        fields.momentumKilogramMetersPerSecond.at(point) != world::Vector3Double{}) {
        return "unexpected component count or initial momentum";
    }
    if (actual.purpose != thermodynamics::EvaluationPurpose::occupiedVolume ||
        actual.volumeCubicMeters != volumeCubicMeters ||
        actual.internalEnergyJoules != fields.internalEnergyJoules.at(point) ||
        actual.internalEnergyJoules != expectedEnergyJoules) {
        return std::format(
            "occupied inventory mismatch, recovered {:.17g} m³, {:.17g} J, expected {:.17g} m³, {:.17g} J",
            actual.volumeCubicMeters, actual.internalEnergyJoules, volumeCubicMeters, expectedEnergyJoules);
    }

    const double density = properties.densityKilogramsPerCubicMeter;
    if (actual.densityKilogramsPerCubicMeter != density) {
        return std::format("S04 recovered {:.17g} kg/m³, expected {:.17g} kg/m³ from S01",
                           actual.densityKilogramsPerCubicMeter, density);
    }
    // S04 inverse regression budgets, independent of the radial tolerance and force discretization.
    if (!(std::abs(actual.pressurePascals - expected.pressurePascals) <= 0.05 &&
          std::abs(actual.temperatureKelvin - expected.temperatureKelvin) <= 1.e-6)) {
        return std::format("S04 recovered {:.17g} Pa, {:.17g} K, expected {:.17g} Pa, {:.17g} K within 0.05 Pa, 1e-6 K",
                           actual.pressurePascals, actual.temperatureKelvin, expected.pressurePascals,
                           expected.temperatureKelvin);
    }
    for (std::size_t index = 0; index < components.size(); ++index) {
        const auto& source = sourceComponents[index];
        const auto& [key, kilograms] = components[index];
        const auto& phases = actual.components[index];
        const auto& reference = expected.components[index];
        if (key != source.component || key != phases.component || key != reference.component ||
            kilograms != source.kilograms * share) {
            return std::format("component {} at {:.17g} kg differs from {} at {:.17g} kg", key, kilograms,
                               source.component, source.kilograms * share);
        }
        if (!(phases.solidMassKilograms >= 0 && phases.liquidMassKilograms >= 0 && phases.solidVolumeCubicMeters >= 0 &&
              phases.liquidVolumeCubicMeters >= 0)) {
            return std::format("component {} has invalid phase masses or volumes", key);
        }
        const double massError =
            std::max(std::abs(phases.solidMassKilograms - share * reference.solidMassKilograms),
                     std::abs(phases.liquidMassKilograms - share * reference.liquidMassKilograms)) /
            kilograms;
        const double volumeError =
            std::max(std::abs(phases.solidVolumeCubicMeters - share * reference.solidVolumeCubicMeters),
                     std::abs(phases.liquidVolumeCubicMeters - share * reference.liquidVolumeCubicMeters)) /
            (share * (reference.solidVolumeCubicMeters + reference.liquidVolumeCubicMeters));
        if (!(massError <= 1.e-10 && volumeError <= 1.e-10)) {
            return std::format("component {} phase errors {:.17g} by mass, {:.17g} by volume exceed 1e-10", key,
                               massError, volumeError);
        }
    }
    return {};
}

std::expected<void, std::string> verifyProjection(const world::MaterialFields& fields,
                                                  std::span<const ThermodynamicState> recovered,
                                                  std::span<const std::size_t> layerByPoint, const RadialInput& input,
                                                  const RadialSolution& solution) {
    if (world::hasMaterialFieldGradients(fields)) {
        return std::unexpected("hydrostatic projection verification requires homogeneous matter at rest");
    }
    if (recovered.size() != fields.extents.size() || recovered.size() != layerByPoint.size() || recovered.empty()) {
        return std::unexpected("Incomplete S01 material recovery or shell assignment");
    }
    std::size_t point = 0;
    std::size_t index = 0;
    for (const auto& layer : input.layers) {
        for (std::size_t offset = 0; offset < layer.shellCount; ++offset, ++index) {
            if (index >= solution.shells.size()) {
                return std::unexpected("Missing radial shell");
            }
            const auto& shell = solution.shells[index];
            auto expected = expectedShell(shell, layer);
            if (!expected) {
                return std::unexpected(std::move(expected.error()));
            }
            world::CompensatedSum occupied;
            while (point < recovered.size() && layerByPoint[point] == index) {
                const auto properties = world::pointProperties(fields, static_cast<std::uint32_t>(point));
                const double volume = properties.volumeCubicMeters;
                const double share = volume / shell.volumeCubicMeters;
                if (auto reason = compareRecoveredPoint(fields, properties, recovered[point], shell.components,
                                                        *expected, share, share * shell.internalEnergyJoules);
                    !reason.empty()) {
                    return std::unexpected(std::format("{} at point {} {}", reason, point, shellLocation(shell)));
                }
                if (const auto entropy = layer.specificEntropyJoulesPerKilogramKelvin) {
                    // Same entropy allowance as the S04 thermal limits round trip.
                    const double actual = recovered[point].specificEntropyJoulesPerKilogramKelvin;
                    if (!(std::abs(actual - *entropy) <= 1.e-9)) {
                        return std::unexpected(
                            std::format("S04 recovered {:.17g} instead of {:.17g} J/(kg K) at point {} {}", actual,
                                        *entropy, point, shellLocation(shell)));
                    }
                }
                world::accumulate(occupied, volume);
                ++point;
            }
            // Same shell volume requirement as the geometry owner. No point can compensate another shell.
            const double error =
                std::abs(world::combined(occupied) - shell.volumeCubicMeters) / shell.volumeCubicMeters;
            if (!(error <= relativeLayerVolumeTolerance)) {
                return std::unexpected(std::format("Relative occupied volume error {:.17g} exceeds {:.17g} at {}",
                                                   error, relativeLayerVolumeTolerance, shellLocation(shell)));
            }
        }
    }
    if (point != recovered.size() || index != solution.shells.size()) {
        return std::unexpected("Unassigned hydrostatic points or shells");
    }
    return {};
}
} // namespace derivean::simulation::hydrostatic::binding
