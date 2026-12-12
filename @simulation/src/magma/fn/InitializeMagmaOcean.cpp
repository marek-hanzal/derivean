#include "magma/fn/InitializeMagmaOcean.hpp"

#include "impact/fn/ProjectHeating.hpp"
#include "interior/fn/ShellGeometry.hpp"
#include "magma/fn/LocalSilicate.hpp"
#include "magma/fn/ReferenceSilicate.hpp"
#include "magma/fn/ThermalBuoyancy.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <span>

namespace derivean::simulation::magma {
namespace {

using Moments = std::vector<impact::HeatingMoments>;

std::optional<Moments> angularProjection(const sphere::VoronoiSphereGrid& grid, const math::Vector3Double& normal) {
    const auto count = grid.totalCellCount;
    const double squaredRadius = grid.planetRadiusMeters * grid.planetRadiusMeters;
    if (count == 0 || grid.cellAreasSquareMeters.size() != count || grid.cellNormalIntegrals.size() != count ||
        grid.cellPolygonVertexCounts.size() != count || grid.cellPolygonCornerDirections.size() != count ||
        !(grid.planetRadiusMeters > 0.0 && std::isfinite(squaredRadius))) {
        return {};
    }
    Moments polygons;
    polygons.reserve(count);
    for (std::size_t index = 0; index < count; ++index) {
        const auto corners = std::span(grid.cellPolygonCornerDirections[index]);
        const auto sides = grid.cellPolygonVertexCounts[index];
        if (sides > corners.size()) {
            return {};
        }
        const auto moments = impact::polygonMoments(corners.first(sides), grid.cellNormalIntegrals[index],
                                                    grid.cellAreasSquareMeters[index] / squaredRadius, normal);
        if (!moments) {
            return {};
        }
        polygons.push_back(*moments);
    }
    return polygons;
}

// Only lateral contrasts contribute to buoyancy. The spherically symmetric
// part of the radial force belongs to the pressure reference.
bool resolveBuoyancy(MantleLayer& layer, double meanTemperature) noexcept {
    const auto& shell = layer.shell;
    for (auto& cell : layer.cells) {
        const double anomaly = thermalDensityAnomaly(shell, cell.temperatureKelvin - meanTemperature);
        cell.densityAnomalyKilogramsPerCubicMeter = anomaly;
        cell.buoyancyMetersPerSecondSquared = outwardBuoyancy(shell, anomaly);
        if (!std::isfinite(cell.buoyancyMetersPerSecondSquared) ||
            !(shell.referenceDensityKilogramsPerCubicMeter + anomaly > 0.0)) {
            return false;
        }
    }
    return true;
}

bool summarizeColumns(MagmaOcean& ocean, const chemistry::ElementMasses& elements, double mantleMass,
                      const impact::ImpactBudget& budget) noexcept {
    double weightedTemperature = 0.0;
    for (std::size_t index = 0; index < ocean.cells.size(); ++index) {
        auto& column = ocean.cells[index];
        column.upperLayerBuoyancyMetersPerSecondSquared =
            ocean.layers.front().cells[index].buoyancyMetersPerSecondSquared;
        weightedTemperature += column.potentialTemperatureKelvin;
        column.potentialTemperatureKelvin /= column.silicateMassKilograms;
        column.meltFraction /= column.silicateMassKilograms;
        for (std::size_t element = 0; element < elements.size(); ++element) {
            ocean.elements[element] += column.elements[element];
        }
        ocean.silicateMassKilograms += column.silicateMassKilograms;
        ocean.enthalpyJoules += column.enthalpyJoules;
    }
    ocean.meanPotentialTemperatureKelvin = weightedTemperature / ocean.silicateMassKilograms;
    constexpr double relativeTolerance = 1.0e-11;
    for (std::size_t element = 0; element < elements.size(); ++element) {
        if (!(std::abs(ocean.elements[element] - elements[element]) <= relativeTolerance * elements[element])) {
            return false;
        }
    }
    // Enthalpy can cross zero. Check the positive deposited energy instead.
    const double deposited = ocean.enthalpyJoules - mantleMass * budget.inheritedEnthalpyJoulesPerKilogram;
    return std::abs(ocean.silicateMassKilograms / mantleMass - 1.0) <= relativeTolerance &&
           std::abs(deposited / budget.mantleHeatingJoules - 1.0) <= relativeTolerance &&
           std::isfinite(ocean.meanPotentialTemperatureKelvin);
}

} // namespace

std::optional<MagmaOcean> initializeMagmaOcean(const sphere::VoronoiSphereGrid& grid,
                                               const chemistry::ElementMasses& elements,
                                               const interior::MantleProfile& profile,
                                               const formation::PreImpactState& contact,
                                               const impact::ImpactBudget& budget) {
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
    for (const auto& shell : profile.shells) {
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
    ocean.cells.resize(grid.totalCellCount);
    ocean.layers.reserve(profile.shells.size());
    ocean.upperLayerDepthMeters = grid.planetRadiusMeters - profile.shells.front().sampleRadiusMeters;
    for (std::size_t depth = 0; depth < profile.shells.size(); ++depth) {
        auto& layer = ocean.layers.emplace_back();
        const auto& shell = profile.shells[depth];
        layer.shell = shell;
        layer.cells.reserve(grid.totalCellCount);
        layer.portions.reserve(grid.totalCellCount);
        const auto interval = meltingInterval(shell.samplePressurePascals);
        if (!interval) {
            return {};
        }
        double weightedTemperature = 0.0;
        for (std::size_t index = 0; index < grid.totalCellCount; ++index) {
            const double mass =
                interior::cellVolumeCubicMeters(shell, grid, index) * shell.referenceDensityKilogramsPerCubicMeter;
            const double gain = heatingScale * impact::heatingWeight(radial[depth], (*polygons)[index]);
            const double enthalpy = mass * (budget.inheritedEnthalpyJoulesPerKilogram + gain);
            const auto reference = evaluateReferenceSilicate(mass, enthalpy);
            if (!reference || !(gain >= 0.0)) {
                return {};
            }
            const double compressed =
                shell.referenceTemperatureKelvin +
                shell.temperatureResponseToPotentialTemperature *
                    (reference->potentialTemperatureKelvin - profile.referencePotentialTemperatureKelvin);
            const auto local = equilibrateSilicate(*interval, compressed, reference->meltFraction);
            if (!(local.temperatureKelvin > 0.0 && std::isfinite(local.temperatureKelvin))) {
                return {};
            }
            auto& portion = layer.portions.emplace_back();
            auto& column = ocean.cells[index];
            const double share = mass / mantleMass;
            for (std::size_t element = 0; element < elements.size(); ++element) {
                portion.elements[element] = elements[element] * share;
                column.elements[element] += portion.elements[element];
            }
            portion.enthalpyJoules = enthalpy;
            portion.potentialTemperatureKelvin = reference->potentialTemperatureKelvin;
            portion.meltFraction = local.meltFraction;
            layer.cells.push_back({index, 1, local.temperatureKelvin, 0.0, 0.0});
            weightedTemperature += mass * local.temperatureKelvin;
            column.silicateMassKilograms += mass;
            column.enthalpyJoules += portion.enthalpyJoules;
            column.potentialTemperatureKelvin += mass * portion.potentialTemperatureKelvin;
            column.meltFraction += mass * portion.meltFraction;
        }
        const double shellMass = shell.volumeCubicMeters * shell.referenceDensityKilogramsPerCubicMeter;
        if (!resolveBuoyancy(layer, weightedTemperature / shellMass)) {
            return {};
        }
    }
    if (!summarizeColumns(ocean, elements, mantleMass, budget)) {
        return {};
    }
    return ocean;
}

} // namespace derivean::simulation::magma
