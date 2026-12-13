#pragma once

#include "hydrostatics/fn/Hydrostatics.hpp"
#include "mantle-circulation/fn/MantleCirculation.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"
#include "mantle-flow/schema/MantleFlow.hpp"
#include "mantle-mixing/fn/MixingDiffusivity.hpp"
#include "mantle-rheology/fn/MantleRheology.hpp"
#include "silicate-strength/fn/CrystalContactFractions.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "thermal-evolution/schema/SilicateColumnState.hpp"

#include <algorithm>
#include <numbers>
#include <numeric>

namespace derivean::simulation::planet {

[[nodiscard]] inline bool mantleResponses(const SilicateColumnState& columns, const world::WorldGrid& grid,
                                          const HydrostaticProfile& profile, std::vector<MantleResponse>& responses) {
    responses.resize(columns.massKilograms.size());
    const auto& radii = grid.sphericalRadiiMeters;
    const auto& temperature = columns.temperatureKelvin;
    for (std::size_t layer = 0; layer < mantleLayers; ++layer) {
        const auto first = layer * grid.totalCellCount;
        const auto end = first + grid.totalCellCount;
        const auto sample = sampleHydrostaticProfile(profile, std::midpoint(radii[layer], radii[layer + 1]));
        if (!sample) {
            return false;
        }
        // Subtract a value on this shell first. An exactly uniform input
        // then has exactly zero buoyancy even with unequal cell masses.
        double totalMass{};
        double deviation{};
        for (auto index = first; index < end; ++index) {
            totalMass += columns.massKilograms[index];
            deviation += columns.massKilograms[index] * (temperature[index] - temperature[first]);
        }
        const double reference = temperature[first] + deviation / totalMass;
        for (auto index = first; index < end; ++index) {
            const auto response =
                mantleResponse(temperature[index], columns.meltMassFraction[index], reference,
                               sample->referenceDensityKilogramsPerCubicMeter, sample->gravityMetersPerSecondSquared,
                               columns.meltingIntervals[layer].solidusKelvin);
            if (!response) {
                return false;
            }
            responses[index] = *response;
        }
    }
    return true;
}

[[nodiscard]] inline bool mixingConductances(const SilicateColumnState& columns, const world::WorldGrid& grid,
                                             const HydrostaticProfile& profile,
                                             std::span<const MantleResponse> responses,
                                             std::span<const double> openingSpecificEnergy,
                                             std::vector<double>& wattsPerKelvin) {
    const auto& radii = grid.sphericalRadiiMeters;
    const auto width = grid.totalCellCount;
    const auto surfaceMelting = silicateMeltingInterval(0.);
    if (!surfaceMelting || openingSpecificEnergy.size() != width) {
        return false;
    }
    wattsPerKelvin.resize((mantleLayers - 1) * width);
    for (std::size_t layer = 0; layer + 1 < mantleLayers; ++layer) {
        const double radius = radii[layer + 1];
        const auto sample = sampleHydrostaticProfile(profile, radius);
        if (!sample) {
            return false;
        }
        const double lowerLength = (radius - radii[layer]) * 0.5;
        const double upperLength = (radii[layer + 2] - radius) * 0.5;
        const double distance = lowerLength + upperLength;
        // Keep unresolved overturn below the horizontal sampling scale.
        // Using mean solid angle avoids a mixing-length imprint of panel skew.
        const double widthMeters = radius * std::sqrt(4. * std::numbers::pi / width);
        const double length =
            std::min({widthMeters, distance, radius - radii.front(), grid.planetRadiusMeters - radius});
        const double areaScale = radius / grid.planetRadiusMeters;
        const double factor = sample->referenceDensityKilogramsPerCubicMeter *
                              silicateHeatCapacityJoulesPerKilogramKelvin * areaScale * areaScale / distance;
        for (std::size_t cell = 0; cell < width; ++cell) {
            const auto lower = layer * width + cell;
            const auto upper = lower + width;
            // Both halves resist the same radial current. Sum drag along
            // the path, including any high-viscosity lid. One dry end member.
            const double viscosity = (lowerLength * responses[lower].dynamicViscosityPascalSeconds +
                                      upperLength * responses[upper].dynamicViscosityPascalSeconds) /
                                     distance;
            const auto diffusivity = mixingDiffusivitySquareMetersPerSecond(
                columns.temperatureKelvin[lower], columns.temperatureKelvin[upper], distance, length,
                sample->gravityMetersPerSecondSquared, sample->referenceDensityKilogramsPerCubicMeter,
                responses[lower].expansivityPerKelvin, viscosity);
            if (!diffusivity) {
                return false;
            }
            double area = grid.cellAreasSquareMeters[cell];
            if (layer == mantleLayers - 2) {
                // Approximate the connected plate area as closed to unresolved
                // overturn only. Use PlateTransport's opening free-surface state.
                // Fourier conduction still spans the full face (Foley & Smye 2018, eq. 5).
                const auto surface = silicateThermalState(openingSpecificEnergy[cell], *surfaceMelting);
                if (!surface) {
                    return false;
                }
                area *= crystalContactFractions(surface->meltMassFraction).open;
            }
            wattsPerKelvin[lower] = *diffusivity * factor * area;
        }
    }
    return true;
}

[[nodiscard]] inline bool transferMixingHeat(SilicateColumnState& columns, std::span<const double> wattsPerKelvin,
                                             double seconds, MantleFlow* flow) {
    const auto width = columns.massKilograms.size() / mantleLayers;
    if (flow) {
        flow->outwardHeatCounts.resize(columns.massKilograms.size());
    }
    for (std::size_t cell = 0; cell < width; ++cell) {
        ColumnValues mass{};
        ColumnValues specificEnergy{};
        std::array<double, mantleLayers - 1> conductance{};
        for (std::size_t layer = 0; layer < mantleLayers; ++layer) {
            const auto index = layer * width + cell;
            mass[layer] = columns.massKilograms[index];
            specificEnergy[layer] =
                world::specificEnergyJoulesPerKilogram(columns.energyCounts[index], columns.massCounts[index]);
            if (layer < conductance.size()) {
                conductance[layer] = wattsPerKelvin[index] * seconds;
            }
        }
        ColumnHeat heat{};
        if (!mixColumn(mass, specificEnergy, conductance, heat)) {
            return false;
        }
        world::QuantityCount incoming{};
        for (std::size_t layer = 0; layer < mantleLayers; ++layer) {
            const auto index = layer * width + cell;
            const auto outgoing = layer < heat.size() ? heat[layer] : 0;
            auto& stock = columns.energyCounts[index];
            world::QuantityCount gain{};
            if (__builtin_sub_overflow(incoming, outgoing, &gain) || __builtin_add_overflow(stock, gain, &stock) ||
                stock <= 0) {
                return false;
            }
            if (flow) {
                flow->outwardHeatCounts[index] = outgoing;
            }
            incoming = outgoing;
        }
    }
    return true;
}

} // namespace derivean::simulation::planet
