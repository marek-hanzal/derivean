#pragma once
#include "planet/schema/PlanetMaterials.hpp"
#include "world-archive/fn/Encoding.hpp"

namespace derivean::simulation::planet {
namespace storage {
template <class Stream, class Body> void precursor(Stream& stream, Body& body) {
    stream(body.silicateElements, body.metalElements, body.massKilograms, body.radiusMeters,
           body.selfGravitationalEnergyJoules, body.mantleEntropyJoulesPerKilogramKelvin,
           body.coreEntropyJoulesPerKilogramKelvin, body.mantle.radiusMeters, body.mantle.pressurePascals,
           body.mantle.internalEnergyJoules);
}

template <class Stream, class Materials> void history(Stream& stream, Materials& materials) {
    auto& impact = materials.preImpact;
    precursor(stream, impact.target);
    precursor(stream, impact.impactor);
    stream(impact.angleRadians, impact.relativeSpeedMetersPerSecond, impact.kineticEnergyJoules,
           impact.mutualPotentialEnergyJoules, impact.orbitalAngularMomentumKilogramMetersSquaredPerSecond,
           impact.mechanicalEnergyJoules, impact.contactNormal, impact.collisionCandidate);
    auto& budget = materials.impactBudget;
    stream(budget.releasedEnergyJoules, budget.mantleEnergyGainJoules, budget.coreEnergyGainJoules,
           budget.unassignedEnergyJoules, budget.mantleCompressionJoules, budget.mantleHeatingJoules,
           budget.inheritedEnthalpyJoulesPerKilogram);
}

template <class Stream, class Materials>
void reservoirs(Stream& stream, Materials& materials, const world::WorldGrid& grid) {
    auto& metal = materials.liquidCore;
    stream(metal.elements, metal.radiusMeters, metal.boundaryPressurePascals, metal.boundaryTemperatureKelvin);
    auto& gas = materials.atmosphere;
    stream(gas.elements, gas.partialPressuresPascals, gas.vaporPressurePascals, gas.surfacePressurePascals,
           gas.meanMolarMassKilogramsPerMole, gas.equilibrationTemperatureKelvin, gas.oxygenFugacityOffsetLog10);
    if constexpr (std::is_same_v<Stream, world::archive::Decoder>) {
        gas.columns.resize(grid.totalCellCount);
    }
    world::archive::require(gas.columns.size() == grid.totalCellCount, "Incomplete atmospheric columns");
    for (auto& column : gas.columns) {
        stream(column.gasMoles, column.momentumKilogramMetersPerSecond, column.vaporElements,
               column.contactTemperatureKelvin, column.surfacePressurePascals, column.gasEnthalpyJoules,
               column.dissolvedCorrectionChangeJoules, column.energyFromRockJoules, column.massFromRockKilograms,
               column.energyResidualJoules);
    }

    auto& ocean = materials.magmaOcean;
    stream(ocean.referencePotentialTemperatureKelvin, ocean.upperLayerDepthMeters, ocean.assemblyReferenceChangeJoules,
           ocean.mechanicalChangeJoules, ocean.gasBoundaryWorkJoules, ocean.evolved);
    const auto count = grid.sphericalRadiiMeters.size() / 2;
    if constexpr (std::is_same_v<Stream, world::archive::Decoder>) {
        ocean.layers.resize(count);
    }
    world::archive::require(count && ocean.layers.size() == count &&
                                grid.sphericalRadiiMeters.size() == 2 * count + 1 &&
                                grid.sphericalRadiiMeters[count] == grid.planetRadiusMeters,
                            "Incomplete pressure profile");
    for (std::size_t index = 0; index < count; ++index) {
        auto& layer = ocean.layers[index];
        auto& shell = layer.shell;
        stream(layer.radialIndex, shell.outerRadiusMeters, shell.innerRadiusMeters, shell.sampleRadiusMeters,
               shell.volumeCubicMeters, shell.outerPressurePascals, shell.innerPressurePascals,
               shell.samplePressurePascals, shell.gravityMetersPerSecondSquared,
               shell.referenceDensityKilogramsPerCubicMeter, shell.referenceTemperatureKelvin,
               shell.temperatureResponseToPotentialTemperature, shell.thermalExpansionPerKelvin);
        world::archive::require(layer.radialIndex == grid.transitionIntervals + count - 1 - index &&
                                    shell.outerRadiusMeters == grid.sphericalRadiiMeters[count - index] &&
                                    shell.innerRadiusMeters == grid.sphericalRadiiMeters[count - index - 1],
                                "Checkpoint radial mismatch");
    }
}
} // namespace storage
} // namespace derivean::simulation::planet
