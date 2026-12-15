#pragma once
#include "gravity/SphereFixture.hpp"
#include "hydrostatic-analytical/ControlSolution.hpp"
#include "hydrostatic-geometry/fn/HydrostaticGeometry.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "hydrostatic-thermal/ThermalInput.hpp"
#include "matter-query/fn/ReadMatter.hpp"

namespace derivean::simulation::test::hydrostaticSpatial {
using gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
using gravitySpheres::checked;
using hydrostaticReference::Profile;

struct SpatialCase {
    std::string name;
    hydrostatic::RadialSolution radial;
    world::MatterView matter;
    std::vector<std::size_t> layerByPoint;
    std::vector<thermodynamics::ThermodynamicState> recovered;
};

inline std::vector<thermodynamics::ThermodynamicState> recover(const world::MaterialFields& fields) {
    auto recovered = hydrostatic::recoverMaterialStates(fields);
    if (!recovered) {
        const auto& error = recovered.error();
        throw std::runtime_error(std::format("S04 recovery at point {} failed: {}",
                                             error.point ? std::to_string(*error.point) : "unknown",
                                             error.materialError.reason));
    }
    if (recovered->size() != fields.extents.size()) {
        throw std::runtime_error("S04 must recover one state per occupied tetrahedron");
    }
    return std::move(*recovered);
}

inline SpatialCase assemble(const hydrostatic::RadialInput& input, unsigned refinement) {
    const auto name = std::format("{} {} K, {} faces", input.layers.size() == 1 ? "Fe" : "Fe and mixture",
                                  input.layers.front().temperatureKelvin, 20U << (2 * refinement));
    auto radial = controlSolution(input);
    if (radial.shells.size() < 4 || radial.shells.size() % 2 != 0) {
        throw std::runtime_error(name + " spatial controls require at least two shells per half");
    }
    std::vector<hydrostatic::GeometryLayer> layers;
    layers.reserve(radial.shells.size());
    for (const auto& shell : radial.shells) {
        layers.push_back({shell.components, shell.volumeCubicMeters, shell.internalEnergyJoules});
    }
    auto geometry = hydrostatic::buildHydrostaticGeometry(layers, refinement, radial.radiusMeters);
    if (!geometry) {
        const auto& error = geometry.error();
        const auto location = error.layer ? std::format(" layer {}", *error.layer) : "";
        throw std::runtime_error(std::format("{}{} geometry failed: {}", name, location, error.reason));
    }
    if (geometry->points.size() != (3 * layers.size() - 2) * (20U << (2 * refinement)) ||
        geometry->points.size() != geometry->layerByPoint.size()) {
        throw std::runtime_error(name + " inconsistent geometry size");
    }
    auto matter = checked(world::makeMatterView(geometry->points, 1, geometry->layout), name);
    auto recovered = recover(*matter->fields);
    return {name, std::move(radial), std::move(matter), std::move(geometry->layerByPoint), std::move(recovered)};
}

inline std::vector<double> recoveredPressures(std::span<const thermodynamics::ThermodynamicState> recovered) {
    std::vector<double> pressures;
    pressures.reserve(recovered.size());
    for (const auto& state : recovered) {
        pressures.push_back(state.pressurePascals);
    }
    return pressures;
}
} // namespace derivean::simulation::test::hydrostaticSpatial
