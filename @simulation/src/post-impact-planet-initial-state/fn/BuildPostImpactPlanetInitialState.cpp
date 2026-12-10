#include "post-impact-planet-initial-state/fn/BuildPostImpactPlanetInitialState.hpp"

#include "post-impact-cooling/fn/MeasurePostImpactSolidDepth.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-planet-initial-state/fn/SeedPostImpactPlanetTemperature.hpp"
#include "post-impact-relief/fn/MeasurePostImpactLidVolumeChange.hpp"

#include <algorithm>
#include <array>

namespace derivean::simulation::postImpact {

std::optional<PostImpactPlanetInitialState> buildPostImpactPlanetInitialState(const PostImpactCoolingSetup& setup,
                                                                              const sphere::VoronoiSphereGrid& grid,
                                                                              std::optional<std::uint64_t> impactSeed) {
    if (grid.cellDirections.size() != postImpactPlanetRegionCount) {
        return std::nullopt;
    }
    const auto offsets = impactSeed ? seedPostImpactPlanetTemperature(grid, *impactSeed)
                                    : std::array<double, postImpactPlanetRegionCount>{};
    PostImpactPlanetInitialState state{};
    for (std::size_t region = 0; region < offsets.size(); ++region) {
        PostImpactPlanetColumn initial{setup.shells, mantlePotentialTemperatureKelvin + offsets[region]};
        if (!applyPostImpactColumnTemperatureOffset(initial, setup.enthalpyTable, offsets[region])) {
            return std::nullopt;
        }
        auto& column = state.frame.columns[region];
        auto& initialEnthalpy = state.initialEnthalpy[region];
        column.surfaceTemperatureKelvin = initial.surfaceTemperatureKelvin;
        const double solidDepth = measurePostImpactSolidDepthMeters(initial.shells, initial.surfaceTemperatureKelvin);
        state.initialLidVolumeChangeCubicMetersPerSquareMeter[region] =
            measurePostImpactLidVolumeChange(initial.shells, initial.surfaceTemperatureKelvin, solidDepth)
                .totalCubicMetersPerSquareMeter;
        column.shells.reserve(initial.shells.size());
        initialEnthalpy.reserve(initial.shells.size());
        for (const auto& shell : initial.shells) {
            initialEnthalpy.push_back(shell.initialEnthalpyJoulesPerSquareMeter);
            column.shells.push_back({shell.enthalpyChangeJoulesPerSquareMeter, shell.equilibrium,
                                     shell.inwardConvectiveConductanceWattsPerSquareMeterKelvin});
        }
    }
    const auto [coolest, warmest] =
        std::ranges::minmax_element(state.frame.columns, {}, &RegionalCoolingColumn::surfaceTemperatureKelvin);
    state.origin = {impactSeed, coolest->surfaceTemperatureKelvin, warmest->surfaceTemperatureKelvin};
    return state;
}

} // namespace derivean::simulation::postImpact
