#include "spatial-thermal/fn/ReadThermalVolume.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "spatial-thermal/fn/MaterialStateSource.hpp"
#include <cmath>
#include <format>
#include <limits>
#include <map>
#include <utility>

namespace derivean::simulation::spatialThermal {
std::expected<ThermalVolumeReading, std::string> readThermalVolume(const world::MatterView& view, world::SpaceBox box,
                                                                   const MaterialStates& material) {
    if (auto valid = validateMaterialSource(view ? view->fields.get() : nullptr, material); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    auto matter = world::readAnalyticVolume(view, box);
    if (!matter) {
        return std::unexpected(std::move(matter.error()));
    }

    ThermalVolumeReading result{std::move(*matter), {}, {}, {}};
    if (result.matter.contributions.empty()) {
        return result;
    }
    const auto& fields = *material.fields;
    const bool singleContributor = result.matter.contributions.size() == 1;
    const double totalMass = world::totalMassKilograms(result.matter);
    if (!world::occupiedMeanDensityKilogramsPerCubicMeter(result.matter)) {
        return std::unexpected("integrated occupied density exceeds numeric range");
    }
    world::CompensatedSum temperature, pressure;
    std::map<std::uint32_t, world::CompensatedSum> liquidMasses;
    for (const auto& [point, occupiedVolume, fraction] : result.matter.contributions) {
        if (hasThermalGradient(fields, point)) {
            return std::unexpected(
                std::format("thermodynamic integration over affine component mass or internal energy "
                            "is unsupported at intersecting point {}",
                            point));
        }
        const auto& state = material.states[point];
        if (auto valid = validateThermalState(fields, point, state); !valid) {
            return std::unexpected(std::move(valid.error()));
        }
        const double pointMass = world::componentMassKilograms(world::pointComponents(fields, point));
        // For one homogeneous source, the normalized mass weight is exactly one.
        const double massWeight = singleContributor ? 1 : fraction * pointMass / totalMass;
        const double volumeWeight = occupiedVolume / result.matter.occupiedCubicMeters;
        if (!(massWeight > 0 && std::isfinite(massWeight) && volumeWeight > 0)) {
            return std::unexpected("thermal volume weight exceeds numeric range");
        }
        world::accumulate(temperature, massWeight * state.temperatureKelvin);
        world::accumulate(pressure, volumeWeight * state.pressurePascals);
        for (const auto& phase : state.components) {
            const double liquid = fraction * phase.liquidMassKilograms;
            if (liquid == 0 && phase.liquidMassKilograms != 0) {
                return std::unexpected("integrated liquid mass exceeds numeric range");
            }
            world::accumulate(liquidMasses[phase.component], liquid);
        }
    }

    result.massWeightedTemperatureKelvin = world::combined(temperature);
    result.volumeWeightedPressurePascals = world::combined(pressure);
    if (!(*result.massWeightedTemperatureKelvin > 0 && std::isfinite(*result.massWeightedTemperatureKelvin) &&
          *result.volumeWeightedPressurePascals >= 0 && std::isfinite(*result.volumeWeightedPressurePascals))) {
        return std::unexpected("integrated temperature or pressure exceeds numeric range");
    }
    result.liquidComponents.reserve(result.matter.components.size());
    for (const auto& component : result.matter.components) {
        const auto phase = liquidMasses.find(component.component);
        const double liquid = phase == liquidMasses.end() ? 0 : world::combined(phase->second);
        const double excess = liquid - component.kilograms;
        // Exact S09d component totals and phase totals using rounded fractions can differ by roundoff.
        constexpr double phaseBalanceTolerance = 4 * std::numeric_limits<double>::epsilon();
        if (!(liquid >= 0 && std::isfinite(liquid) && excess <= phaseBalanceTolerance * component.kilograms)) {
            return std::unexpected(
                std::format("integrated liquid mass of component {} exceeds its S09d mass", component.component));
        }
        result.liquidComponents.push_back({component.component, excess > 0 ? component.kilograms : liquid});
    }
    return result;
}
} // namespace derivean::simulation::spatialThermal
