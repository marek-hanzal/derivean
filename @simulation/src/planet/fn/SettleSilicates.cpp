#include "planet/fn/SettleSilicates.hpp"

#include "atmosphere/fn/PartitionAtmosphere.hpp"
#include "impact/fn/ProjectHeating.hpp"
#include "interior/fn/BuildMantleProfile.hpp"
#include "interior/fn/SettleProfile.hpp"
#include "magma/fn/ReadSilicate.hpp"
#include "magma/fn/SilicateDensity.hpp"
#include "world-grid/constant/Resolution.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <numeric>
#include <span>
#include <utility>
#include <vector>

namespace derivean::simulation::planet {
namespace {
using Moments = std::vector<impact::HeatingMoments>;

std::optional<Moments> angularProjection(const world::WorldGrid& grid, const math::Vector3Double& normal) {
    const auto count = grid.totalCellCount;
    const double squaredRadius = grid.planetRadiusMeters * grid.planetRadiusMeters;
    if (count == 0 || grid.cellAreasSquareMeters.size() != count || grid.cellNormalIntegrals.size() != count ||
        grid.cellPolygonCornerDirections.size() != count ||
        !(grid.planetRadiusMeters > 0.0 && std::isfinite(squaredRadius))) {
        return {};
    }
    Moments polygons;
    polygons.reserve(count);
    for (std::size_t index = 0; index < count; ++index) {
        const auto corners = std::span(grid.cellPolygonCornerDirections[index]);
        const auto moments = impact::polygonMoments(corners, grid.cellNormalIntegrals[index],
                                                    grid.cellAreasSquareMeters[index] / squaredRadius, normal);
        if (!moments) {
            return {};
        }
        polygons.push_back(*moments);
    }
    return polygons;
}

double sumMass(const chemistry::ElementMasses& elements) {
    return std::accumulate(elements.begin(), elements.end(), 0.);
}

Settlement distribute(PlanetInterior& solution, const Moments& polygons, std::span<const double> sphereFractions,
                      double heatingScale, double& totalMass, double& heatingWeight, double& densityChange) {
    const auto& contact = solution.preImpact;
    auto& settled = solution.silicates;
    const auto radius = solution.radiusMeters;
    const auto& budget = solution.impactBudget;
    for (std::size_t depth = 0; depth < settled.profile.shells.size(); ++depth) {
        auto& shell = settled.profile.shells[depth];
        const auto moments = impact::shellHeating(contact.angleRadians, shell.innerRadiusMeters / radius,
                                                  shell.outerRadiusMeters / radius);
        const auto interval = magma::meltingInterval(shell.samplePressurePascals);
        if (!moments || !interval) {
            return Settlement::Invalid;
        }
        double shellMass = 0., weightedMass = 0.;
        for (std::size_t index = 0; index < polygons.size(); ++index) {
            const double weight = impact::heatingWeight(*moments, polygons[index]);
            const double energy = budget.inheritedEnthalpyJoulesPerKilogram + heatingScale * weight;
            auto& deposit = settled.deposits[depth * polygons.size() + index];
            const double volume = sphereFractions[index] * shell.volumeCubicMeters;
            const auto phase =
                magma::readSilicate(1., energy, shell, settled.profile.referencePotentialTemperatureKelvin, *interval);
            if (!phase || !(weight >= 0.)) {
                return Settlement::Invalid;
            }
            if (phase->temperatureKelvin > pyrolite::maximumLiquidTemperatureKelvin ||
                (phase->meltFraction > 0. && phase->temperatureKelvin < pyrolite::minimumLiquidTemperatureKelvin)) {
                return Settlement::OutsideThermalDomain;
            }
            const auto density = magma::silicateDensityKilogramsPerCubicMeter(shell.samplePressurePascals, *phase,
                                                                              deposit.massKilograms / volume);
            if (!density) {
                return Settlement::Invalid;
            }
            deposit.massKilograms = volume * *density;
            deposit.enthalpyJoules = deposit.massKilograms * energy;
            shellMass += deposit.massKilograms;
            weightedMass += deposit.massKilograms * weight;
        }
        totalMass += shellMass;
        heatingWeight += weightedMass;
        const double mean = shellMass / shell.volumeCubicMeters;
        densityChange = std::max(densityChange, std::abs(mean / shell.referenceDensityKilogramsPerCubicMeter - 1.));
        shell.referenceDensityKilogramsPerCubicMeter = mean;
    }
    return Settlement::Converged;
}
} // namespace

Settlement settleSilicates(PlanetInterior& solution, std::uint32_t panelWidth) {
    auto& core = solution.liquidCore;
    auto& settled = solution.silicates;
    const double coreMass = sumMass(core.elements);
    const auto& contact = solution.preImpact;
    const double planetMass = contact.target.massKilograms + contact.impactor.massKilograms;
    const auto initial = interior::buildMantleProfile(
        solution.radiusMeters, core.radiusMeters, coreMass, sumMass(solution.retainedSilicate),
        solution.atmosphere.surfacePressurePascals, settled.profile.referencePotentialTemperatureKelvin,
        world::surfaceCellCount(world::detailedPanelWidth));
    const auto grid =
        world::buildWorldGrid(panelWidth, std::array{core.radiusMeters, solution.radiusMeters}, solution.radiusMeters);
    if (!initial || !grid) {
        return Settlement::Invalid;
    }
    const auto polygons = angularProjection(*grid, contact.contactNormal);
    if (!polygons) {
        return Settlement::Invalid;
    }
    std::vector<double> fractions;
    fractions.reserve(grid->totalCellCount);
    for (const double area : grid->cellAreasSquareMeters) {
        fractions.push_back(area / (4. * std::numbers::pi * solution.radiusMeters * solution.radiusMeters));
    }
    settled.panelWidth = panelWidth;
    settled.profile = *initial;
    settled.deposits.resize(polygons->size() * initial->shells.size());
    double normalization = 0.;
    for (const auto& shell : initial->shells) {
        const auto moments = impact::shellHeating(contact.angleRadians, shell.innerRadiusMeters / solution.radiusMeters,
                                                  shell.outerRadiusMeters / solution.radiusMeters);
        if (!moments) {
            return Settlement::Invalid;
        }
        normalization += moments->constant * shell.referenceDensityKilogramsPerCubicMeter * shell.volumeCubicMeters;
    }

    auto& radius = solution.radiusMeters;
    const auto cube = [](double length) {
        return length * length * length;
    };
    for (unsigned iteration = 0; iteration < 64; ++iteration) {
        chemistry::ElementMasses mantle{};
        for (std::size_t index = 0; index < mantle.size(); ++index) {
            mantle[index] = contact.target.silicateElements[index] + contact.impactor.silicateElements[index];
        }
        auto gas = atmosphere::partitionAtmosphere(mantle, planetMass, radius);
        if (!gas) {
            return Settlement::Invalid;
        }
        for (std::size_t index = 0; index < mantle.size(); ++index) {
            solution.retainedSilicate[index] = mantle[index] - gas->elements[index];
        }
        const double retained = sumMass(solution.retainedSilicate);
        const auto& budget = solution.impactBudget;
        const auto reference = magma::evaluateReferenceSilicate(
            retained, retained * budget.inheritedEnthalpyJoulesPerKilogram + budget.mantleHeatingJoules);
        if (!reference || !(normalization > 0.)) {
            return Settlement::Invalid;
        }
        settled.profile.referencePotentialTemperatureKelvin = reference->potentialTemperatureKelvin;
        if (!interior::settleProfile(settled.profile, *initial, radius, coreMass, gas->surfacePressurePascals)) {
            return Settlement::Invalid;
        }
        double mass = 0., weight = 0., change = 0.;
        const auto outcome = distribute(solution, *polygons, fractions, budget.mantleHeatingJoules / normalization,
                                        mass, weight, change);
        if (outcome != Settlement::Converged) {
            return outcome;
        }
        if (!(mass > 0. && weight > 0.)) {
            return Settlement::Invalid;
        }
        constexpr double tolerance = 5.e-13;
        if (std::abs(mass / retained - 1.) < tolerance && std::abs(weight / normalization - 1.) < tolerance &&
            change < tolerance) {
            core.boundaryPressurePascals = settled.profile.shells.back().innerPressurePascals;
            solution.atmosphere = std::move(*gas);
            return Settlement::Converged;
        }
        // Change the available volume and the specific heating together. Never
        // rescale a converged cell's mass or deposit the collision energy twice.
        const double adjustment = retained / mass;
        radius = std::cbrt(cube(core.radiusMeters) + (cube(radius) - cube(core.radiusMeters)) * adjustment);
        normalization = weight * adjustment;
    }
    return Settlement::Invalid;
}
} // namespace derivean::simulation::planet
