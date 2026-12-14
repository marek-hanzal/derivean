#pragma once
#include "mixture/schema/Balance.hpp"
#include "mixture/schema/Composition.hpp"
#include "thermodynamics/fn/Mixture.hpp"

namespace derivean::simulation::thermodynamics::mixture {
template <typename Value> using Result = std::expected<Value, ThermodynamicError>;
using Equilibria = std::vector<ComponentEquilibrium>;

[[nodiscard]] Result<Composition> bindComposition(std::span<const world::ComponentMass> components,
                                                  std::span<const ComponentLaw> laws);
[[nodiscard]] Result<TemperatureRange> commonRange(const Composition& composition, double pressurePascals,
                                                   EvaluationPurpose purpose,
                                                   std::optional<double> requestedTemperatureKelvin = {});
[[nodiscard]] Result<Equilibria> evaluateComponents(const Composition& composition, double pressurePascals,
                                                    double temperatureKelvin, EvaluationPurpose purpose);
[[nodiscard]] Result<Balance> sumContributions(const Composition& composition, const Equilibria& equilibria,
                                               bool upper = false);
[[nodiscard]] Result<ThermodynamicState> reportState(const Composition& composition, double pressurePascals,
                                                     double temperatureKelvin, const Equilibria& equilibria,
                                                     const Balance& balance, EvaluationPurpose purpose);
[[nodiscard]] PhaseProperties combineEndpoints(const PhaseProperties& lower, const PhaseProperties& upper,
                                               double upperShare);
[[nodiscard]] double intersectionLiquidKilograms(double kilograms, double fraction);
[[nodiscard]] ComponentEquilibrium atIntersectionFraction(const ComponentEquilibrium& endpoints, double fraction);
[[nodiscard]] Result<Balance> resolveEnergy(const Composition& composition, Equilibria& equilibria,
                                            std::optional<double> targetJoules);
void selectShare(ComponentEquilibrium& equilibrium, double upperShare);
} // namespace derivean::simulation::thermodynamics::mixture
