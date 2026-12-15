#include "initial-equilibrium/fn/Project.hpp"
#include "hydrostatic-geometry/constant/LayerVolumeTolerance.hpp"
#include "hydrostatic-geometry/fn/BoundingLayout.hpp"
#include "hydrostatic-geometry/fn/HydrostaticGeometry.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::initialEquilibrium {
namespace {
// Keep the S06 angular geometry and ordering. The homogeneous shell distribution is private
// scratch until every occupied tetrahedron has received its own S04 density and specific energy.
std::expected<void, std::string> distribute(Solution& result, std::span<const Column> columns) {
    constexpr double tolerance = hydrostatic::relativeLayerVolumeTolerance;
    auto& geometry = result.geometry;
    const auto faces = geometry.points.size() / (3 * columns.size() - 2);
    result.pressurePascalsByPoint.reserve(geometry.points.size());
    result.occupied.reserve(columns.size());
    std::size_t point = 0;
    for (std::size_t layer = 0; layer < columns.size(); ++layer) {
        const auto& column = columns[layer];
        const auto& shell = result.radial.shells[layer];
        const double prescribedKilograms = world::componentMassKilograms(shell.components);
        std::vector<world::CompensatedSum> componentSums(shell.components.size());
        world::CompensatedSum occupiedVolume, energy, magnitude;
        for (std::size_t face = 0; face < faces; ++face) {
            for (std::size_t part = layer == 0 ? 2 : 0; part < 3; ++part, ++point) {
                auto& input = geometry.points[point];
                const double volume = materialVolumeCubicMeters(input.extent);
                accumulate(occupiedVolume, volume);
                const double kilograms = volume * column.densityKilogramsPerCubicMeter[part];
                const double fraction = kilograms / prescribedKilograms;
                for (std::size_t index = 0; index < shell.components.size(); ++index) {
                    auto& component = input.components[index];
                    component.kilograms = shell.components[index].kilograms * fraction;
                    if (!(component.kilograms > 0) || !std::isnormal(component.kilograms)) {
                        return std::unexpected(
                            std::format("Unresolved component {} at point {}", component.component, point));
                    }
                    accumulate(componentSums[index], component.kilograms);
                }
                input.internalEnergyJoules =
                    world::componentMassKilograms(input.components) * column.specificEnergyJoulesPerKilogram[part];
                accumulate(energy, input.internalEnergyJoules);
                accumulate(magnitude, std::abs(input.internalEnergyJoules));
                result.pressurePascalsByPoint.push_back(column.pressurePascals[part]);
            }
        }
        for (std::size_t index = 0; index < shell.components.size(); ++index) {
            const auto [component, kilograms] = shell.components[index];
            const double error = std::abs(combined(componentSums[index]) - kilograms) / kilograms;
            if (!(error <= tolerance)) {
                return std::unexpected(
                    std::format("Initial shell {} component {} relative mass error {}", layer, component, error));
            }
            auto& maximum = result.radial.diagnostics.maximumRelativeComponentMassError;
            maximum = std::max(maximum, error);
        }
        if (!std::isfinite(combined(magnitude)) ||
            !(std::abs(combined(energy) - shell.internalEnergyJoules) <= tolerance * combined(magnitude))) {
            return std::unexpected(std::format("Initial shell {} received {} J, expected {} J", layer, combined(energy),
                                               shell.internalEnergyJoules));
        }
        result.occupied.push_back({combined(occupiedVolume), combined(energy)});
    }
    return {};
}
} // namespace

std::expected<Solution, std::string> project(hydrostatic::RadialSolution radial, std::span<const Column> columns,
                                             unsigned surfaceRefinements, double emptyMarginMeters) {
    std::vector<hydrostatic::GeometryLayer> layers;
    layers.reserve(radial.shells.size());
    for (const auto& shell : radial.shells) {
        layers.push_back({shell.components, shell.volumeCubicMeters, shell.internalEnergyJoules});
    }
    auto geometry = hydrostatic::buildHydrostaticGeometry(layers, surfaceRefinements, emptyMarginMeters);
    if (!geometry) {
        return std::unexpected(std::move(geometry.error().reason));
    }
    std::vector<world::MaterialVolume> volumes;
    volumes.reserve(geometry->points.size());
    for (const auto& point : geometry->points) {
        volumes.push_back(point.extent);
    }
    auto layout = hydrostatic::boundingSpatialLayout(volumes, emptyMarginMeters);
    if (!layout) {
        return std::unexpected(std::move(layout.error()));
    }
    geometry->layout = *layout;
    Solution result{std::move(radial), std::move(*geometry), {}, {}};
    if (auto distributed = distribute(result, columns); !distributed) {
        return std::unexpected(std::move(distributed.error()));
    }
    return result;
}
} // namespace derivean::simulation::initialEquilibrium
