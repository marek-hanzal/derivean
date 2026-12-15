#pragma once
#include "CycleGraph.hpp"
#include "ThermalFrame.hpp"
#include "matter/ControlVolumes.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <cmath>
#include <format>

namespace derivean::engine::test::cycle {
// Control inputs. The inventory on either side of the pulse has the same mass and occupied volume.
inline constexpr double meltingPressurePascals = 10e9;
inline constexpr double imposedJoulesPerKilogram = 790'000;
inline constexpr double requestedLiquidFraction = 0.5;
inline constexpr double pointVolumeCubicMeters = 0.25 / pointsPerLayer;

inline material::ThermodynamicState meltingInventory(const PointLaws& laws) {
    const auto& iron = laws.value.front();
    constexpr auto purpose = material::EvaluationPurpose::occupiedVolume;
    const auto range = iron.temperatureRange(meltingPressurePascals, purpose);
    if (!range || range->transitionTemperaturesKelvin.size() != 2) {
        throw std::runtime_error(range ? "iron has no melting band at the control pressure" : range.error().reason);
    }
    const double temperature = std::lerp(range->transitionTemperaturesKelvin.front(),
                                         range->transitionTemperaturesKelvin.back(), requestedLiquidFraction);
    const std::array kilogram{world::ComponentMass{iron.component, 1}};
    const auto state =
        material::evaluateAtPressureAndTemperature(kilogram, laws.value, meltingPressurePascals, temperature);
    if (!state) {
        throw std::runtime_error(state.error().reason);
    }
    return *state;
}

inline ThermalFrame frame(const PointLaws& laws, const world::MatterView& matter) {
    auto readings = readThermodynamics(laws, matter->fields);
    if (!readings) {
        throw std::runtime_error(readings.error());
    }
    return {matter, std::move(*readings)};
}

inline ThermalFrame initialFrame(const PointLaws& laws) {
    const auto melting = meltingInventory(laws);
    const std::array kilogram{world::ComponentMass{material::ironComponent, 1}};
    const auto cover = material::evaluateAtPressureAndTemperature(kilogram, laws.value, 1e9, 1000);
    if (!cover) {
        throw std::runtime_error(cover.error().reason);
    }
    simulation::test::ControlPoints points;
    const auto layer = [&](double bottom, double volumePerKilogram, double joulesPerKilogram) {
        simulation::test::appendLayer(
            points, 0, 1,
            [=](double) {
                return bottom;
            },
            [=](double) {
                return bottom + 0.25;
            },
            [=](const world::MaterialVolume& extent) {
                const double mass = world::materialVolumeCubicMeters(extent) / volumePerKilogram;
                return world::MaterialPointInput{
                    extent, {{material::ironComponent, mass}}, mass * joulesPerKilogram, {}};
            });
    };
    layer(0, melting.volumeCubicMeters, melting.internalEnergyJoules);
    layer(0.5, melting.volumeCubicMeters, melting.internalEnergyJoules - imposedJoulesPerKilogram);
    layer(0.75, cover->volumeCubicMeters, cover->internalEnergyJoules);
    world::MatterView matter;
    // All 18 points and the empty gap share one spatial cell.
    if (auto result = simulation::commitMatter(matter, points, {simulation::test::unitCube, 1, points.size()});
        !result) {
        throw std::runtime_error(result.error());
    }
    return frame(laws, matter);
}

inline double pulseJoules(const ThermalFrame& initial) {
    const auto point = world::pointProperties(*initial.matter->fields, firstHeatedPoint);
    return point.massKilograms * imposedJoulesPerKilogram;
}
} // namespace derivean::engine::test::cycle
