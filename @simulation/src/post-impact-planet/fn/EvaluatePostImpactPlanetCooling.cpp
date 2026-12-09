#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "mixture-radial-cooling/fn/AdvanceMixtureRadialCooling.hpp"
#include "post-impact-convection/fn/PreparePostImpactConvection.hpp"
#include "post-impact-cooling/fn/BuildPostImpactCoolingSetup.hpp"
#include "post-impact-cooling/fn/MeasurePostImpactSolidDepth.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "post-impact-planet-heat/fn/ExchangePostImpactPlanetHeat.hpp"
#include "post-impact-planet-initial-state/fn/SeedPostImpactPlanetTemperature.hpp"
#include "post-impact-planet-insolation/fn/ComputePostImpactInsolation.hpp"
#include "post-impact-relief/fn/MeasurePostImpactLidVolumeChange.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::postImpact {

namespace {

using Columns = std::array<PostImpactPlanetColumn, postImpactPlanetRegionCount>;
using RegionalFluxes = std::array<double, postImpactPlanetRegionCount>;

[[nodiscard]] bool advanceColumns(const PostImpactCoolingSetup& setup, Columns& trial,
    std::span<mixtureRadialCooling::MixtureCoolingIteration> scratch, const RegionalFluxes& insolation, double stepSeconds) {
    for (std::size_t region = 0; region < trial.size(); ++region) {
        auto& column = trial[region];
        preparePostImpactConvection(column.shells, column.surfaceTemperatureKelvin);
        const auto temperature = mixtureRadialCooling::advanceMixtureRadialCooling(setup.enthalpyTable,
            column.shells, scratch, setup.surfaceResistance, bareSurfaceEmissivity, stepSeconds, insolation[region]);
        if (!temperature) return false;
        column.surfaceTemperatureKelvin = *temperature;
    }
    return true;
}

} // namespace

std::optional<PostImpactPlanetCooling> evaluatePostImpactPlanetCooling(double elapsedSeconds, bool includeSunlight,
    std::optional<std::uint64_t> impactSeed) {
    if (!std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0) return std::nullopt;
    const auto& grid = postImpactPlanetGrid();
    if (grid.cellDirections.size() != postImpactPlanetRegionCount) return std::nullopt;
    const auto offsets = impactSeed ? seedPostImpactPlanetTemperature(grid, *impactSeed) : RegionalFluxes{};
    PostImpactPlanetCooling result{};
    for (std::size_t region = 0; region < offsets.size(); ++region) {
        result.surfaceTemperaturesKelvin[region] = mantlePotentialTemperatureKelvin + offsets[region];
    }
    if (elapsedSeconds == 0.0) return result;
    auto setup = buildPostImpactCoolingSetup(coolingSamplesPerDoubling);
    if (!setup) return std::nullopt;
    initializeMantleAdiabat(setup->shells);
    Columns columns;
    columns.fill({setup->shells, mantlePotentialTemperatureKelvin});
    for (std::size_t region = 0; region < columns.size(); ++region) {
        columns[region].surfaceTemperatureKelvin = result.surfaceTemperaturesKelvin[region];
        if (!applyPostImpactColumnTemperatureOffset(columns[region], setup->enthalpyTable, offsets[region])) return std::nullopt;
    }
    Columns trial = columns;
    const auto insolation = includeSunlight ? computePostImpactInsolation(grid) : RegionalFluxes{};
    std::vector<mixtureRadialCooling::MixtureCoolingIteration> scratch(setup->shells.size());

    double ageSeconds = 0.0;
    double nextStepLimitSeconds = setup->firstStepSeconds;
    while (ageSeconds < elapsedSeconds) {
        double step = std::min({elapsedSeconds - ageSeconds, nextStepLimitSeconds,
            std::max(setup->firstStepSeconds, ageSeconds * setup->stepGrowth)});
        while (true) {
            if (ageSeconds + step <= ageSeconds) return std::nullopt;
            trial = columns;
            const auto exchanged = exchangePostImpactPlanetHeat(grid, setup->enthalpyTable, trial, step);
            if (exchanged && advanceColumns(*setup, trial, scratch, insolation, step)) {
                result.transferredHeatFromWarmRegionsJoules += *exchanged;
                break;
            }
            step *= 0.5;
        }
        columns.swap(trial);
        for (std::size_t region = 0; region < columns.size(); ++region) {
            const double radiation = material::computeRadiativeHeatFluxWattsPerSquareMeter(
                bareSurfaceEmissivity, columns[region].surfaceTemperatureKelvin, 0.0);
            result.radiatedEnergyJoules += radiation * grid.cellAreasSquareMeters[region] * step;
        }
        ageSeconds += step;
        nextStepLimitSeconds = step * (1.0 + setup->stepGrowth);
    }
    for (std::size_t region = 0; region < columns.size(); ++region) {
        const double area = grid.cellAreasSquareMeters[region];
        const auto& column = columns[region];
        result.surfaceTemperaturesKelvin[region] = column.surfaceTemperatureKelvin;
        const double solidDepth = measurePostImpactSolidDepthMeters(column.shells, column.surfaceTemperatureKelvin);
        const auto volumeChange = measurePostImpactLidVolumeChange(column.shells, column.surfaceTemperatureKelvin, solidDepth);
        result.surfaceContraction[region] = {solidDepth, volumeChange.totalCubicMetersPerSquareMeter};
        result.absorbedEnergyJoules += insolation[region] * area * elapsedSeconds;
        for (const auto& shell : column.shells) {
            result.storedEnergyLossJoules -= shell.enthalpyChangeJoulesPerSquareMeter * area;
        }
    }
    return result;
}

} // namespace derivean::simulation::postImpact
