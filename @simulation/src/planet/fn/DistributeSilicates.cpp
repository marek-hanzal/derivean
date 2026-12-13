#include "planet/fn/DistributeSilicates.hpp"
#include "impact/fn/ProjectHeating.hpp"
#include "magma/fn/ReadSilicate.hpp"
#include "magma/fn/SilicateDensity.hpp"
#include "planet/fn/SettleSurface.hpp"
#include <thread>

namespace derivean::simulation::planet {
namespace {

Settlement solveColumns(PlanetInterior& solution, std::span<const impact::HeatingMoments> polygons,
                        std::span<const double> sphereFractions, const atmosphere::InitialAtmosphere& inherited,
                        std::span<const double> areas, double heatingScale,
                        std::span<const impact::HeatingMoments> heating, std::size_t first, std::size_t end,
                        double& change) {
    auto& settled = solution.silicates;
    const auto reference = settled.profile.referencePotentialTemperatureKelvin;
    for (std::size_t depth = 0; depth < heating.size(); ++depth) {
        const auto& shell = settled.profile.shells[depth];
        const auto interval = magma::meltingInterval(shell.samplePressurePascals);
        if (!interval) {
            return Settlement::Invalid;
        }
        for (std::size_t index = first; index < end; ++index) {
            const double weight = impact::heatingWeight(heating[depth], polygons[index]);
            double energy = solution.impactBudget.inheritedEnthalpyJoulesPerKilogram + heatingScale * weight;
            auto& deposit = settled.deposits[depth * polygons.size() + index];
            const double volume = sphereFractions[index] * shell.volumeCubicMeters;
            double trialMass = 0.;
            if (depth == 0) {
                const auto initial = magma::readSilicate(1., energy, shell, reference, *interval);
                if (!initial) {
                    return Settlement::Invalid;
                }
                if (initial->temperatureKelvin > pyrolite::maximumLiquidTemperatureKelvin ||
                    initial->meltFraction < 1.) {
                    return Settlement::OutsideThermalDomain;
                }
                if (!settleSurface(solution, inherited, index, volume, areas[index], energy, trialMass)) {
                    return Settlement::Invalid;
                }
            }
            const auto phase = magma::readSilicate(1., energy, shell, reference, *interval);
            if (!phase || !(weight >= 0.)) {
                return Settlement::Invalid;
            }
            if (phase->temperatureKelvin > pyrolite::maximumLiquidTemperatureKelvin ||
                (phase->meltFraction > 0. && phase->temperatureKelvin < pyrolite::minimumLiquidTemperatureKelvin)) {
                return Settlement::OutsideThermalDomain;
            }
            const auto mixture =
                magma::silicateVolume(shell.samplePressurePascals, *phase, deposit.massKilograms / volume);
            if (!mixture) {
                return Settlement::Invalid;
            }
            deposit.massKilograms = volume * mixture->densityKilogramsPerCubicMeter;
            deposit.enthalpyJoules = deposit.massKilograms * energy;
            if (depth == 0) {
                const double heated = deposit.massKilograms + solution.atmosphere.columns[index].massFromRockKilograms;
                change = std::max(change, std::abs(heated / trialMass - 1.));
            }
        }
    }
    return Settlement::Converged;
}
} // namespace

Settlement distributeSilicates(PlanetInterior& solution, std::span<const impact::HeatingMoments> polygons,
                               std::span<const double> sphereFractions, const atmosphere::InitialAtmosphere& inherited,
                               std::span<const double> areas, double heatingScale, double& totalMass,
                               double& heatingWeight, double& densityChange) {
    auto& settled = solution.silicates;
    const auto radius = solution.radiusMeters;
    std::vector<impact::HeatingMoments> heating;
    for (const auto& shell : settled.profile.shells) {
        const auto moments = impact::shellHeating(solution.preImpact.angleRadians, shell.innerRadiusMeters / radius,
                                                  shell.outerRadiusMeters / radius);
        if (!moments) {
            return Settlement::Invalid;
        }
        heating.push_back(*moments);
    }
    // Disjoint column ranges read the same radial state. Avoid thread startup
    // on small grids and leave one logical processor available to the caller's host.
    const std::size_t processors = std::max(2u, std::thread::hardware_concurrency());
    // Fix range boundaries independently of hardware. Each range stops at
    // its first failure, so even rejected histories must keep these boundaries.
    const auto ranges = std::max<std::size_t>(1, polygons.size() / 512);
    const auto count = std::min(processors - 1, ranges);
    std::vector<Settlement> outcomes(ranges);
    std::vector<double> changes(ranges);
    const auto solve = [&](std::size_t worker) {
        for (auto range = worker; range < ranges; range += count) {
            double largest = 0.;
            outcomes[range] =
                solveColumns(solution, polygons, sphereFractions, inherited, areas, heatingScale, heating,
                             polygons.size() * range / ranges, polygons.size() * (range + 1) / ranges, largest);
            changes[range] = largest;
        }
    };
    {
        std::vector<std::jthread> workers;
        for (std::size_t index = 1; index < count; ++index) {
            workers.emplace_back(solve, index);
        }
        solve(0);
    }
    if (std::ranges::find(outcomes, Settlement::Invalid) != outcomes.end()) {
        return Settlement::Invalid;
    }
    if (std::ranges::find(outcomes, Settlement::OutsideThermalDomain) != outcomes.end()) {
        return Settlement::OutsideThermalDomain;
    }
    densityChange = *std::ranges::max_element(changes);
    // Keep reduction order independent of the worker count and scheduling.
    for (std::size_t depth = 0; depth < heating.size(); ++depth) {
        auto& shell = settled.profile.shells[depth];
        double shellMass = 0., weightedMass = 0.;
        for (std::size_t index = 0; index < polygons.size(); ++index) {
            const double mass = settled.deposits[depth * polygons.size() + index].massKilograms;
            shellMass += mass;
            const double heated = depth == 0 ? mass + solution.atmosphere.columns[index].massFromRockKilograms : mass;
            weightedMass += heated * impact::heatingWeight(heating[depth], polygons[index]);
        }
        totalMass += shellMass;
        heatingWeight += weightedMass;
        const double mean = shellMass / shell.volumeCubicMeters;
        densityChange = std::max(densityChange, std::abs(mean / shell.referenceDensityKilogramsPerCubicMeter - 1.));
        shell.referenceDensityKilogramsPerCubicMeter = mean;
    }
    return Settlement::Converged;
}
} // namespace derivean::simulation::planet
