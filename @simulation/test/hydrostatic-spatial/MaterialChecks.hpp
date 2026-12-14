#pragma once
#include "hydrostatic-spatial/SpatialCase.hpp"

namespace derivean::simulation::test::hydrostaticSpatial {
inline void checkTotals(int& failures, const SpatialCase& body, const hydrostatic::RadialInput& input) {
    const auto reading = checked(readVolume(body.matter, body.matter->layout.coverage), body.name);
    const auto* name = body.name.c_str();
    requireSimulationCondition(failures,
                               reading.contributions.size() == body.recovered.size() &&
                                   reading.components.size() == input.inventory.size() &&
                                   reading.momentumKilogramMetersPerSecond == world::Vector3Double{},
                               (body.name + " complete stationary inventory").c_str());
    for (const auto& target : input.inventory) {
        const auto found = std::ranges::find(reading.components, target.component, &world::ComponentMass::component);
        const auto label = std::format("{} component {}", body.name, target.component);
        requireSimulationNear(failures, label.c_str(), found == reading.components.end() ? 0 : found->kilograms,
                              target.kilograms, target.kilograms * 1e-13, "kg");
    }
    requireSimulationNear(failures, name, reading.occupiedCubicMeters, body.radial.volumeCubicMeters,
                          1e-13 * body.radial.volumeCubicMeters, "m^3");
    requireSimulationNear(failures, name, reading.internalEnergyJoules, body.radial.internalEnergyJoules,
                          1e-13 * std::abs(body.radial.internalEnergyJoules), "J");
    const auto center = checked(readPosition(body.matter, {}), body.name);
    requireSimulationCondition(failures, center.material && body.layerByPoint.at(center.material->point) == 0,
                               (body.name + " occupied center").c_str());
}

inline void checkPoint(int& failures, const SpatialCase& body, std::size_t point) {
    const auto& state = body.recovered.at(point);
    const auto& shell = body.radial.shells.at(body.layerByPoint.at(point));
    const auto inputs =
        std::format("{} point {}, q=[{},{}]", body.name, point, shell.innerMassFraction, shell.outerMassFraction);
    const auto components = world::pointComponents(*body.matter->fields, point);
    const double density = world::componentMassKilograms(shell.components) / shell.volumeCubicMeters;
    requireSimulationNear(failures, inputs.c_str(), state.pressurePascals, shell.pressurePascals, 0.05, "Pa");
    requireSimulationNear(failures, inputs.c_str(), state.temperatureKelvin, shell.temperatureKelvin, 1e-6, "K");
    requireSimulationNear(failures, inputs.c_str(), state.densityKilogramsPerCubicMeter, density, 1e-8, "kg/m^3");
    // All components are on pure phase branches for these particular controls. verifyProjection
    // compares the full forward and inverse phase inventories separately.
    const double liquidFraction = shell.temperatureKelvin == 1500 ? 0 : 1;
    for (std::size_t index = 0; index < components.size(); ++index) {
        const auto& phases = state.components.at(index);
        const auto& stored = components[index];
        const auto label = std::format("{} component {}", inputs, stored.component);
        requireSimulationNear(failures, label.c_str(), phases.solidMassKilograms + phases.liquidMassKilograms,
                              stored.kilograms, 1e-13 * stored.kilograms, "kg");
        requireSimulationNear(failures, label.c_str(), phases.liquidMassKilograms / stored.kilograms, liquidFraction,
                              1e-10, "liquid kg/kg");
        requireSimulationNear(failures, label.c_str(),
                              phases.liquidVolumeCubicMeters /
                                  (phases.liquidVolumeCubicMeters + phases.solidVolumeCubicMeters),
                              liquidFraction, 1e-10, "liquid m^3/m^3");
    }
}

// Reconstruct both limits from the S01 half-mass reading. Integrate the constant and cubic terms in
// enclosed mass separately, using the measured mass and occupied volume of this layer (docs/hydrostatic-spatial.md).
inline double pressureDrop(double innerMeters, double outerMeters, double excessMassKilograms, double density) {
    const double excess = innerMeters == 0 ? 0 : excessMassKilograms * (1 / innerMeters - 1 / outerMeters);
    const double local = 2 * std::numbers::pi / 3 * density * (outerMeters * outerMeters - innerMeters * innerMeters);
    return newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * density * (excess + local);
}

inline void checkLayers(int& failures, const SpatialCase& body, std::size_t faces) {
    std::size_t point = 0;
    double enclosedMass = 0;
    double enclosedVolume = 0;
    double previousPressure = body.radial.centralPressurePascals;
    const auto radius = [](double volume) {
        return std::cbrt(3 * volume / (4 * std::numbers::pi));
    };
    for (std::size_t layer = 0; layer < body.radial.shells.size(); ++layer) {
        const auto& shell = body.radial.shells[layer];
        const auto inputs = std::format("{} layer {}", body.name, layer);
        const auto first = point;
        const auto end = point + (layer == 0 ? 1 : 3) * faces;
        world::CompensatedSum mass;
        world::CompensatedSum volume;
        for (; point < end; ++point) {
            if (body.layerByPoint.at(point) != layer) {
                throw std::runtime_error(std::format("{} misplaced point {}", inputs, point));
            }
            checkPoint(failures, body, point);
            const auto& fields = *body.matter->fields;
            accumulate(mass, world::componentMassKilograms(world::pointComponents(fields, point)));
            accumulate(volume, materialVolumeCubicMeters(fields.extents.at(point)));
        }
        const double density = combined(mass) / combined(volume);
        const double inner = radius(enclosedVolume);
        const double middle = radius(enclosedVolume + 0.5 * combined(volume));
        const double excessMass = enclosedMass - density * enclosedVolume;
        enclosedVolume += combined(volume);
        enclosedMass += combined(mass);
        const double outer = radius(enclosedVolume);
        const double fromOutside =
            body.recovered.at(first).pressurePascals + pressureDrop(inner, middle, excessMass, density);
        requireSimulationNear(failures, inputs.c_str(), fromOutside, previousPressure, 2, "Pa");
        previousPressure =
            body.recovered.at(end - 1).pressurePascals - pressureDrop(middle, outer, excessMass, density);
        requireSimulationNear(failures, inputs.c_str(), previousPressure, shell.outerPressurePascals, 1, "Pa");
        requireSimulationNear(failures, inputs.c_str(), enclosedMass / body.radial.massKilograms,
                              shell.outerMassFraction, 1e-13, "kg/kg");
        requireSimulationNear(failures, inputs.c_str(), outer, shell.outerRadiusMeters, 1e-7, "m");
    }
    requireSimulationCondition(failures,
                               point == body.recovered.size() && point == body.layerByPoint.size() &&
                                   body.radial.shells.back().outerPressurePascals == 0,
                               (body.name + " all tetrahedra through the zero pressure face").c_str());
    requireSimulationNear(failures, (body.name + " recovered free boundary").c_str(), previousPressure, 0, 1, "Pa");
}
} // namespace derivean::simulation::test::hydrostaticSpatial
