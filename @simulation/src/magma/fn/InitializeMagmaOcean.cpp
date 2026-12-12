#include "magma/fn/InitializeMagmaOcean.hpp"

#include "impact/fn/ProjectHeating.hpp"
#include "magma/fn/ConservesMantleInventory.hpp"
#include "magma/fn/RefreshMagmaOcean.hpp"
#include "magma/fn/SilicateInventory.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <span>

namespace derivean::simulation::magma {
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

} // namespace

std::optional<MagmaOcean> initializeMagmaOcean(world::MaterialInventory& inventory,
                                               const chemistry::ElementMasses& elements,
                                               const interior::MantleProfile& profile,
                                               const formation::PreImpactState& contact,
                                               const impact::ImpactBudget& budget) {
    const auto& grid = *inventory.grid;
    const auto polygons = angularProjection(grid, contact.contactNormal);
    const double mantleMass = std::accumulate(elements.begin(), elements.end(), 0.0);
    if (!polygons || profile.shells.empty() || !(profile.shells.back().innerPressurePascals <= 140.0e9) ||
        !(mantleMass > 0.0 && std::isfinite(mantleMass) && budget.mantleHeatingJoules > 0.0) ||
        !std::ranges::all_of(elements, [](double mass) {
            return mass >= 0.0;
        })) {
        return {};
    }

    // Degrees one and two integrate to zero over the sphere. Normalize the
    // complete fit once using the actual shell masses, before updating any volume.
    Moments radial;
    radial.reserve(profile.shells.size());
    double weightedMass = 0.0;
    if (profile.shells.size() >= grid.sphericalRadiiMeters.size()) {
        return {};
    }
    for (const auto& shell : profile.shells) {
        // Assembly copies these radii directly. Every material volume must match its pressure interval.
        const auto outer = profile.shells.size() - radial.size();
        if (grid.sphericalRadiiMeters[outer] != shell.outerRadiusMeters ||
            grid.sphericalRadiiMeters[outer - 1] != shell.innerRadiusMeters) {
            return {};
        }
        const auto moments =
            impact::shellHeating(contact.angleRadians, shell.innerRadiusMeters / grid.planetRadiusMeters,
                                 shell.outerRadiusMeters / grid.planetRadiusMeters);
        if (!moments) {
            return {};
        }
        radial.push_back(*moments);
        weightedMass += moments->constant * shell.volumeCubicMeters * shell.referenceDensityKilogramsPerCubicMeter;
    }
    if (!(weightedMass > 0.0 && std::isfinite(weightedMass))) {
        return {};
    }
    const double heatingScale = budget.mantleHeatingJoules / weightedMass;
    MagmaOcean ocean;
    ocean.referencePotentialTemperatureKelvin = profile.referencePotentialTemperatureKelvin;
    ocean.layers.reserve(profile.shells.size());
    ocean.upperLayerDepthMeters = grid.planetRadiusMeters - profile.shells.front().sampleRadiusMeters;
    for (std::size_t depth = 0; depth < profile.shells.size(); ++depth) {
        auto& layer = ocean.layers.emplace_back();
        const auto& shell = profile.shells[depth];
        layer.shell = shell;
        layer.radialIndex = grid.transitionIntervals + static_cast<std::uint32_t>(profile.shells.size() - 1 - depth);
        for (std::uint32_t index = 0; index < grid.totalCellCount; ++index) {
            const auto address = world::columnAddress(grid, layer.radialIndex, index);
            const double mass = world::volumeCubicMeters(grid, address) * shell.referenceDensityKilogramsPerCubicMeter;
            const double gain = heatingScale * impact::heatingWeight(radial[depth], (*polygons)[index]);
            const double enthalpy = mass * (budget.inheritedEnthalpyJoulesPerKilogram + gain);
            const auto balance = world::makeBalance(mass, enthalpy);
            if (!(gain >= 0.0) || !balance) {
                return {};
            }
            const world::MaterialContribution contribution{retainedSilicateIdentity(), {*balance, 0, 0, address}};
            if (!world::assignMaterial(inventory, address, std::span(&contribution, 1))) {
                return {};
            }
        }
    }
    if (!refreshMagmaOcean(ocean, inventory) || !conservesMantleInventory(ocean, elements, budget)) {
        return {};
    }
    return ocean;
}

} // namespace derivean::simulation::magma
