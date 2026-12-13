#pragma once
#include "interior/fn/ShellGravity.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "silicate-motion/schema/ReferenceLayer.hpp"
#include <numeric>
#include <span>

namespace derivean::simulation::motion {

inline std::vector<ReferenceLayer> referenceProfile(const planet::PlanetMaterials& materials) {
    const auto& metal = materials.liquidCore.elements;
    double mass = std::accumulate(metal.begin(), metal.end(), 0.);
    const auto& layers = materials.magmaOcean.layers;
    std::vector<ReferenceLayer> profile(layers.size());
    for (auto depth = layers.size(); depth-- > 0;) {
        const auto& shell = layers[depth].shell;
        profile[depth] = {&shell, mass};
        mass += shell.volumeCubicMeters * shell.referenceDensityKilogramsPerCubicMeter;
    }
    double potential = 0.;
    for (auto& layer : profile) {
        const auto& shell = *layer.shell;
        const auto difference = [&](double radius) {
            return interior::shellPotentialDifference(shell, layer.enclosedMass, radius, shell.outerRadiusMeters);
        };
        layer.outerPotential = potential;
        layer.samplePotential = potential - difference(shell.sampleRadiusMeters);
        potential -= difference(shell.innerRadiusMeters);
    }
    return profile;
}

// The radial reference stays fixed even when a sample crosses into another shell.
// Above the assembled surface continue the local hydrostatic gradient.
inline std::pair<double, double> pressureAndPotential(std::span<const ReferenceLayer> profile, std::size_t depth,
                                                      double radius) {
    while (depth && radius > profile[depth].shell->outerRadiusMeters) {
        --depth;
    }
    while (depth + 1 < profile.size() && radius < profile[depth].shell->innerRadiusMeters) {
        ++depth;
    }
    const auto& layer = profile[depth];
    const auto& shell = *layer.shell;
    const double drop =
        radius > shell.outerRadiusMeters
            ? (shell.outerRadiusMeters - radius) * shell.gravityMetersPerSecondSquared
            : interior::shellPotentialDifference(shell, layer.enclosedMass, radius, shell.outerRadiusMeters);
    return {shell.outerPressurePascals + shell.referenceDensityKilogramsPerCubicMeter * drop,
            layer.outerPotential - drop};
}
} // namespace derivean::simulation::motion
