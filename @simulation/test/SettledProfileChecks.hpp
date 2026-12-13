#pragma once
#include "SimulationTestSupport.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "magma/fn/ReadSilicate.hpp"
#include "magma/fn/SilicateDensity.hpp"
#include "planet/schema/PlanetAssembly.hpp"
#include "silicate-stock/fn/LocalState.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <ranges>

namespace derivean::simulation::test {
// Check the assembled inventory, independently of the iteration's cached weights.
inline void checkSettledProfile(int& failures, const planet::PlanetAssembly& assembly) {
    const auto& materials = *assembly.materials;
    const auto& grid = *assembly.grid;
    const auto& ocean = materials.magmaOcean;
    const auto& metal = materials.liquidCore.elements;
    double enclosedMass = std::accumulate(metal.begin(), metal.end(), 0.);
    double pressure = materials.liquidCore.boundaryPressurePascals;
    double maximumDensityError = 0.;
    for (const auto& layer : ocean.layers | std::views::reverse) {
        const auto& shell = layer.shell;
        double shellMass = 0.;
        const auto interval = magma::meltingInterval(shell.samplePressurePascals);
        if (!interval) {
            requireSimulationCondition(failures, false, "Missing phase interval at shell pressure");
            return;
        }
        for (std::uint32_t column = 0; column < grid.totalCellCount; ++column) {
            const auto address = world::columnAddress(grid, layer.radialIndex, column);
            const auto view = world::materialAt(*materials.inventory, address);
            if (view.portions.size() != 1) {
                requireSimulationCondition(failures, false, "One retained portion per initial sample");
                return;
            }
            const auto& balance = view.portions.front().balance;
            const double mass = world::massKilograms(balance);
            shellMass += mass;
            const auto fractions =
                magma::silicateFractions(materials.inventory->compositions.at(view.portions.front().composition));
            const auto local = magma::localState(balance, world::volumeCubicMeters(grid, address),
                                                 magma::formationOffset(*fractions), shell);
            const auto mixture = local ? magma::silicateVolume(shell.samplePressurePascals,
                                                               {0., local->temperatureKelvin, local->meltFraction})
                                       : std::nullopt;
            if (!mixture) {
                requireSimulationCondition(failures, false, "Missing density in accepted dry state");
                return;
            }
            maximumDensityError = std::max(
                maximumDensityError,
                std::abs(mass / world::volumeCubicMeters(grid, address) / mixture->densityKilogramsPerCubicMeter - 1.));
        }
        const double mean = shellMass / shell.volumeCubicMeters;
        requireSimulationNear(failures, "Pressure reference follows deposited mass", mean,
                              shell.referenceDensityKilogramsPerCubicMeter, 1.e-8, "kg/m³");
        // Integrate dP/dr outward from the core with Simpson quadrature, independent of the closed form.
        constexpr int subdivisions = 64;
        const double inner = shell.innerRadiusMeters;
        const double step = (shell.outerRadiusMeters - inner) / subdivisions;
        double derivativeSum = 0.;
        for (int point = 0; point <= subdivisions; ++point) {
            const double radius = inner + point * step;
            const double enclosed =
                enclosedMass + 4. * std::numbers::pi / 3. * mean * (radius * radius * radius - inner * inner * inner);
            const double weight = point == 0 || point == subdivisions ? 1. : point % 2 == 0 ? 2. : 4.;
            derivativeSum += weight * gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                             mean * enclosed / (radius * radius);
        }
        pressure -= step * derivativeSum / 3.;
        requireSimulationNear(failures, "Hydrostatic shell, outward integration", pressure, shell.outerPressurePascals,
                              0.1, "Pa");
        enclosedMass += shellMass;
    }
    requireSimulationNear(failures, "Integrated pressure reaches gas load", pressure,
                          materials.atmosphere.surfacePressurePascals, 0.1, "Pa");
    requireSimulationNear(failures, "Largest local occupied-volume residual", maximumDensityError, 0., 1.e-11,
                          "relative");
}
} // namespace derivean::simulation::test
