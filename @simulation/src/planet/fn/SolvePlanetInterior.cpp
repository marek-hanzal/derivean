#include "planet/fn/SolvePlanetInterior.hpp"
#include "planet/fn/SettleSilicates.hpp"

#include "atmosphere/fn/PartitionAtmosphere.hpp"
#include "formation/fn/BuildPreImpactState.hpp"
#include "impact/fn/MergerEnergy.hpp"
#include "interior/fn/MantleHydrostatics.hpp"
#include "interior/fn/MantleThermodynamics.hpp"
#include "magma/fn/ReferenceSilicate.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-grid/constant/Resolution.hpp"

#include <cmath>
#include <numbers>
#include <numeric>
#include <utility>

namespace derivean::simulation::planet {

namespace {
std::optional<PlanetInterior> referenceInterior(const formation::PreImpactState& preImpact) {
    const double planetMassKilograms = preImpact.target.massKilograms + preImpact.impactor.massKilograms;
    if (!(planetMassKilograms > magma::bulkSilicateMassKilograms && std::isfinite(planetMassKilograms))) {
        return {};
    }
    const auto budget = impact::mergerEnergy(preImpact);
    if (!budget) {
        return {};
    }
    // Full retention. Both metal and silicate inventories cross the origin once.
    chemistry::ElementMasses mantle{};
    chemistry::ElementMasses metal{};
    for (std::size_t index = 0; index < chemistry::elementCount; ++index) {
        mantle[index] = preImpact.target.silicateElements[index] + preImpact.impactor.silicateElements[index];
        metal[index] = preImpact.target.metalElements[index] + preImpact.impactor.metalElements[index];
    }
    const double coreMass = std::accumulate(metal.begin(), metal.end(), 0.0);
    // Initial bracket only. The mean mantle density is bracketed broadly
    // around that of a compressed liquid column. Verify both signs below.
    const auto radiusForMeanDensity = [](double density) {
        return std::cbrt(liquidCoreRadiusMeters * liquidCoreRadiusMeters * liquidCoreRadiusMeters +
                         3.0 * magma::bulkSilicateMassKilograms / (4.0 * std::numbers::pi * density));
    };
    double lower = radiusForMeanDensity(5000.0);
    double upper = radiusForMeanDensity(3000.0);
    double lowerResidual = 0.0;
    double upperResidual = 0.0;
    double radius = lower;
    for (unsigned iteration = 0; iteration < 56; ++iteration) {
        auto gas = atmosphere::partitionAtmosphere(mantle, planetMassKilograms, radius);
        if (!gas) {
            return {};
        }
        chemistry::ElementMasses retained{};
        for (std::size_t element = 0; element < mantle.size(); ++element) {
            retained[element] = mantle[element] - gas->elements[element];
        }
        const double retainedMass = std::accumulate(retained.begin(), retained.end(), 0.0);
        // The spherical density reference uses the enthalpy of the retained silicates.
        // Each volume receives its own share of the heating after the grid is built.
        const auto reference = magma::evaluateReferenceSilicate(
            retainedMass, retainedMass * budget->inheritedEnthalpyJoulesPerKilogram + budget->mantleHeatingJoules);
        if (!reference) {
            return {};
        }
        const auto surface = interior::surfaceState(coreMass + retainedMass, gas->surfacePressurePascals,
                                                    reference->potentialTemperatureKelvin);
        const auto base = interior::descend(surface, radius, liquidCoreRadiusMeters);
        const double residual = base.enclosedMassKilograms - coreMass;
        if (!(base.enclosedMassKilograms > 0.0 && std::isfinite(residual))) {
            return {};
        }
        if (std::abs(residual) <= 1.0e-14 * retainedMass) {
            const double pressure =
                interior::evaluateMelt(base.densityKilogramsPerCubicMeter, base.temperatureKelvin).pressurePascals;
            if (!(pressure > gas->surfacePressurePascals && pressure <= 140.0e9)) {
                return {};
            }
            const interior::LiquidCore core{metal, liquidCoreRadiusMeters, pressure,
                                            initialCoreBoundaryTemperatureKelvin};
            PlanetInterior candidate{preImpact, *budget, radius, core, retained, std::move(*gas)};
            candidate.silicates.profile.referencePotentialTemperatureKelvin = reference->potentialTemperatureKelvin;
            return candidate;
        }
        if ((iteration == 0 && residual < 0.0) || (iteration == 1 && residual > 0.0)) {
            return {};
        }
        if (residual > 0.0) {
            lower = radius;
            lowerResidual = residual;
        } else {
            upper = radius;
            upperResidual = residual;
        }
        // Regula falsi. Each trial recomputes gas pressure and retained melt
        // together. No trial geometry is published or cached.
        radius = iteration == 0 ? upper : lower + (upper - lower) * lowerResidual / (lowerResidual - upperResidual);
    }
    return {};
}

} // namespace

std::optional<PlanetInterior> solvePlanetInterior(const formation::PreImpactState& preImpact,
                                                  std::uint32_t panelWidth) {
    auto solution = referenceInterior(preImpact);
    if (!solution || settleSilicates(*solution, panelWidth) != Settlement::Converged) {
        return {};
    }
    return solution;
}

std::optional<PlanetInterior> selectPlanetInterior(std::uint64_t seed, double planetMassKilograms) {
    // One deterministic sequence in step -1. Reject histories only for a documented
    // material domain limit. A solver or inventory failure must remain observable.
    constexpr std::uint32_t maximumCandidates = 128;
    for (std::uint32_t index = 0; index < maximumCandidates; ++index) {
        const auto history = formation::buildPreImpactState(seed, planetMassKilograms, index);
        if (!history) {
            return {};
        }
        auto solution = referenceInterior(*history);
        if (!solution) {
            return {};
        }
        switch (settleSilicates(*solution, world::planetPanelWidth)) {
        case Settlement::Converged:
            return solution;
        case Settlement::OutsideThermalDomain:
            break;
        case Settlement::Invalid:
            return {};
        }
    }
    return {};
}

} // namespace derivean::simulation::planet
