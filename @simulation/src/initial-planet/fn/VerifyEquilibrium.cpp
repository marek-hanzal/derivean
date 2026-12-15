#include "initial-planet/fn/VerifyEquilibrium.hpp"
#include "gravity/fn/Gravity.hpp"
#include "hydrostatic-balance/fn/Balance.hpp"
#include "hydrostatic-balance/fn/PressureForces.hpp"
#include "hydrostatic-geometry/constant/LayerVolumeTolerance.hpp"
#include "hydrostatic-graph/fn/VerifyProjection.hpp"
#include "initial-planet/fn/ShellPressureForces.hpp"
#include "isentropic/fn/EntropySection.hpp"
#include "isentropic/fn/Isentropic.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "mixture/fn/PressureTrial.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>

namespace derivean::simulation::initialPlanet {
namespace {
constexpr double epsilon = std::numeric_limits<double>::epsilon();

std::string checkComposition(const world::MaterialFields& fields, const world::PointProperties& properties,
                             const thermodynamics::ThermodynamicState& state, const hydrostatic::RadialLayer& layer) {
    const double entropy = *layer.specificEntropyJoulesPerKilogramKelvin;
    if (!(std::abs(state.specificEntropyJoulesPerKilogramKelvin - entropy) <= 1.e-9)) {
        return std::format("S04 recovered {} J/(kg K), expected {} J/(kg K) within 1e-9 J/(kg K)",
                           state.specificEntropyJoulesPerKilogramKelvin, entropy);
    }
    const auto components = world::pointComponents(fields, properties.point);
    for (const auto& [key, fraction] : layer.components) {
        const auto found = std::ranges::find(components, key, &world::ComponentMass::component);
        const double kilograms = found == components.end() ? 0 : found->kilograms;
        const double actual = kilograms / properties.massKilograms;
        if (!(std::abs(actual - fraction) <= 8 * epsilon * fraction)) {
            return std::format("component {} mass fraction {}, expected {} within {} relative", key, actual, fraction,
                               8 * epsilon);
        }
    }
    return {};
}

std::expected<void, std::string> verifyProjection(const world::MaterialFields& fields,
                                                  const hydrostatic::RadialInput& input,
                                                  const initialEquilibrium::Solution& equilibrium,
                                                  std::span<const thermodynamics::ThermodynamicState> materialStates) {
    const auto& shells = equilibrium.radial.shells;
    const auto& layers = equilibrium.geometry.layerByPoint;
    const auto count = fields.extents.size();
    if (count == 0 || count != layers.size() || count != equilibrium.pressurePascalsByPoint.size() ||
        count != materialStates.size() || count != equilibrium.geometry.points.size() ||
        shells.size() != equilibrium.occupied.size() || input.layers.size() != 1 ||
        input.layers.front().shellCount != shells.size() ||
        !input.layers.front().specificEntropyJoulesPerKilogramKelvin || world::hasMaterialFieldGradients(fields)) {
        return std::unexpected("Incomplete S07 equilibrium or nonuniform S01 fields");
    }
    constexpr double tolerance = hydrostatic::relativeLayerVolumeTolerance;
    const std::array laws{thermodynamics::ironLaw(), thermodynamics::forsteriteLaw()};
    const auto& layer = input.layers.front();
    std::size_t point = 0;
    for (std::size_t index = 0; index < shells.size(); ++index) {
        const auto& shell = equilibrium.occupied[index];
        const double kilograms = world::componentMassKilograms(shells[index].components);
        world::CompensatedSum occupied, mass, energy, absoluteEnergy;
        while (point < count && layers[point] == index) {
            const auto reject = [&](const std::string& reason) {
                return std::unexpected(std::format("S07 shell {} point {}. {}", index, point, reason));
            };
            const auto properties = world::pointProperties(fields, static_cast<std::uint32_t>(point));
            const auto& state = materialStates[point];
            if (const auto error = checkComposition(fields, properties, state, layer); !error.empty()) {
                return reject(error);
            }
            const double pressure = equilibrium.pressurePascalsByPoint[point];
            if (!(pressure > 0 && std::isfinite(pressure) && state.pressurePascals > 0 && kilograms > 0)) {
                return reject(std::format("invalid pressure {} Pa, recovered {} Pa or shell mass {} kg", pressure,
                                          state.pressurePascals, kilograms));
            }
            const auto& source = equilibrium.geometry.points[point];
            if (source.extent.cornersMeters != fields.extents[point].cornersMeters) {
                return reject("S01 differs from the equilibrium geometry");
            }
            const double entropy = *layer.specificEntropyJoulesPerKilogramKelvin;
            auto reference = thermodynamics::evaluateAtPressureAndEntropy(source.components, laws, pressure, entropy);
            // At the three-phase intersection p and s alone leave one free phase share. S01 fixes V.
            if (!reference && reference.error().failure == thermodynamics::ThermodynamicFailure::ambiguousState &&
                pressure == laws.back().solidusIntersectionPascals) {
                const auto composition = thermodynamics::mixture::bindComposition(source.components, laws);
                if (!composition) {
                    return reject(composition.error().reason);
                }
                const auto volume = properties.volumeCubicMeters;
                reference = thermodynamics::isentropic::entropySection(*composition, pressure, entropy, volume);
                if (reference && !(std::abs(reference->volumeCubicMeters - volume) <=
                                   thermodynamics::mixture::volumeTolerance({volume, source.internalEnergyJoules}))) {
                    return reject(std::format("Three-phase volume {} m³ does not cover {} m³ at {} Pa",
                                              reference->volumeCubicMeters, volume, pressure));
                }
            }
            if (!reference) {
                return reject(reference.error().reason);
            }
            const auto error = hydrostatic::binding::compareRecoveredPoint(fields, properties, state, source.components,
                                                                           *reference, 1., source.internalEnergyJoules);
            if (!error.empty()) {
                return reject(error);
            }
            accumulate(occupied, properties.volumeCubicMeters);
            accumulate(mass, properties.massKilograms);
            accumulate(energy, fields.internalEnergyJoules[point]);
            accumulate(absoluteEnergy, std::abs(fields.internalEnergyJoules[point]));
            ++point;
        }
        if (!(shell.volumeCubicMeters > 0 && kilograms > 0 && std::isfinite(combined(absoluteEnergy)) &&
              std::abs(combined(occupied) - shell.volumeCubicMeters) <= tolerance * shell.volumeCubicMeters &&
              std::abs(combined(mass) - kilograms) <= tolerance * kilograms &&
              std::abs(combined(energy) - shell.internalEnergyJoules) <= tolerance * combined(absoluteEnergy))) {
            return std::unexpected(std::format("S07 shell {} has {} m³, {} kg, {} J, expected {} m³, {} kg, {} J "
                                               "within {} relative to absolute contributions",
                                               index, combined(occupied), combined(mass), combined(energy),
                                               shell.volumeCubicMeters, kilograms, shell.internalEnergyJoules,
                                               tolerance));
        }
    }
    if (point != count) {
        return std::unexpected(std::format("S07 missing shell for point {}", point));
    }
    return {};
}

std::string locate(const auto& failure) {
    return failure.point ? std::format("S07 point {}. {}", *failure.point, failure.reason) : "S07 " + failure.reason;
}
} // namespace

std::expected<hydrostatic::HydrostaticBalance, std::string> verifyEquilibrium(
    const std::shared_ptr<const world::MaterialFields>& fields, const hydrostatic::RadialInput& input,
    const initialEquilibrium::Solution& equilibrium, std::span<const thermodynamics::ThermodynamicState> materialStates,
    double maximumRelativeForceResidual, std::stop_token cancellation) {
    if (!fields || !(maximumRelativeForceResidual > 0 && maximumRelativeForceResidual < 1)) {
        return std::unexpected("S07 requires material and a relative force tolerance between zero and one");
    }
    if (auto match = verifyProjection(*fields, input, equilibrium, materialStates); !match) {
        return std::unexpected(std::move(match.error()));
    }
    const auto field = gravity::assembleGravityField(fields);
    if (!field) {
        return std::unexpected("S07 " + field.error());
    }
    const auto shells = hydrostatic::balance::measureShells(**field, equilibrium.geometry.layerByPoint);
    if (!shells) {
        return std::unexpected(locate(shells.error()));
    }
    auto pressureForcesNewtons = shellPressureForces(*fields, *shells, materialStates);
    if (!pressureForcesNewtons) {
        return std::unexpected(std::move(pressureForcesNewtons.error()));
    }
    auto mechanics = gravity::gravityMechanicsWithDiagnostics(*field, cancellation);
    if (!mechanics) {
        return std::unexpected(locate(mechanics.error()));
    }
    std::vector<world::Vector3Double> gravityForcesNewtons;
    gravityForcesNewtons.reserve(mechanics->volumes.size());
    for (const auto& volume : mechanics->volumes) {
        gravityForcesNewtons.push_back(volume.forceNewtons);
    }
    const auto diagnostics = hydrostatic::balance::measureForces(*field, gravityForcesNewtons, *pressureForcesNewtons,
                                                                 *shells, maximumRelativeForceResidual);
    if (!diagnostics) {
        const auto& failure = diagnostics.error();
        return std::unexpected(failure.diagnostics ? "S07 " + failure.reason : locate(failure));
    }
    return hydrostatic::HydrostaticBalance{std::move(*mechanics), std::move(*pressureForcesNewtons),
                                           std::move(gravityForcesNewtons), *diagnostics};
}
} // namespace derivean::simulation::initialPlanet
