#include "voxel-material/fn/SelectVoxelMaterial.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <map>
#include <tuple>
#include <vector>

namespace derivean::render {
namespace {
constexpr double relativeAreaRoundoff = 32 * std::numeric_limits<double>::epsilon();

using OpticalState = std::pair<double, double>;

struct OpticalExposure {
    world::CompensatedSum areaSquareMeters;
    double largestPointAreaSquareMeters;
    std::uint32_t largestPoint;
};

struct ComponentExposure {
    world::CompensatedSum areaSquareMeters;
    std::map<OpticalState, OpticalExposure> opticalStates;
};

double largestArea(const auto& exposures) {
    return world::combined(std::ranges::max_element(exposures, {}, [](const auto& entry) {
                               return world::combined(entry.second.areaSquareMeters);
                           })->second.areaSquareMeters);
}

auto selectByArea(const auto& exposures, double maximumSquareMeters) {
    return std::ranges::find_if(exposures, [&](const auto& entry) {
        return maximumSquareMeters - world::combined(entry.second.areaSquareMeters) <=
               relativeAreaRoundoff * maximumSquareMeters;
    });
}
} // namespace

std::expected<std::optional<VoxelMaterialSource>, std::string> selectVoxelMaterial(
    std::span<const engine::voxelGrid::ExposedContribution> exposures,
    std::span<const simulation::thermodynamics::ThermodynamicState> states) {
    if (!std::ranges::all_of(exposures, [](const auto& exposure) {
            return exposure.areaSquareMeters >= 0 && std::isfinite(exposure.areaSquareMeters);
        })) {
        return std::unexpected("voxel exposure area must be finite and nonnegative");
    }
    const auto exposureOrder = [](const auto& left, const auto& right) {
        return std::tie(left.point, left.areaSquareMeters) < std::tie(right.point, right.areaSquareMeters);
    };
    std::vector<engine::voxelGrid::ExposedContribution> orderedExposures;
    if (!std::ranges::is_sorted(exposures, exposureOrder)) {
        orderedExposures.assign(exposures.begin(), exposures.end());
        std::ranges::sort(orderedExposures, exposureOrder);
        exposures = orderedExposures;
    }

    std::map<std::uint32_t, ComponentExposure> components;
    for (auto exposure = exposures.begin(); exposure != exposures.end();) {
        const auto point = exposure->point;
        world::CompensatedSum pointArea;
        do {
            world::accumulate(pointArea, exposure->areaSquareMeters);
            ++exposure;
        } while (exposure != exposures.end() && exposure->point == point);

        const double pointAreaSquareMeters = world::combined(pointArea);
        if (pointAreaSquareMeters == 0) {
            continue;
        }
        if (!std::isfinite(pointAreaSquareMeters) || point >= states.size()) {
            return std::unexpected(std::format("invalid exposed area or missing S04 source at point {}", point));
        }
        const auto& state = states[point];
        if (state.purpose != simulation::thermodynamics::EvaluationPurpose::occupiedVolume ||
            !(state.temperatureKelvin > 0) || !std::isfinite(state.temperatureKelvin) ||
            !(state.volumeCubicMeters > 0) || !std::isfinite(state.volumeCubicMeters) || state.components.empty()) {
            return std::unexpected(std::format("missing occupied S04 material at exposed point {}", point));
        }

        // Normalize with the S04 phase sum so pure components cover exactly the entire exposed patch.
        world::CompensatedSum phaseVolume;
        for (const auto& phases : state.components) {
            const double componentVolumeCubicMeters = phases.solidVolumeCubicMeters + phases.liquidVolumeCubicMeters;
            if (!(phases.solidVolumeCubicMeters >= 0 && phases.liquidVolumeCubicMeters >= 0) ||
                !(componentVolumeCubicMeters > 0) || !std::isfinite(componentVolumeCubicMeters)) {
                return std::unexpected(std::format("invalid S04 phase volumes for component {} at exposed point {}",
                                                   phases.component, point));
            }
            world::accumulate(phaseVolume, componentVolumeCubicMeters);
        }
        const double phaseVolumeCubicMeters = world::combined(phaseVolume);
        if (!std::isfinite(phaseVolumeCubicMeters)) {
            return std::unexpected(std::format("unrepresentable S04 phase volume sum at exposed point {}", point));
        }
        for (const auto& phases : state.components) {
            const double componentVolumeCubicMeters = phases.solidVolumeCubicMeters + phases.liquidVolumeCubicMeters;
            const double componentAreaSquareMeters =
                pointAreaSquareMeters * (componentVolumeCubicMeters / phaseVolumeCubicMeters);
            auto& component = components[phases.component];
            world::accumulate(component.areaSquareMeters, componentAreaSquareMeters);
            const OpticalState opticalState{state.temperatureKelvin,
                                            phases.liquidVolumeCubicMeters / componentVolumeCubicMeters};
            auto& opticalExposure =
                component.opticalStates.try_emplace(opticalState, OpticalExposure{{}, componentAreaSquareMeters, point})
                    .first->second;
            world::accumulate(opticalExposure.areaSquareMeters, componentAreaSquareMeters);
            if (componentAreaSquareMeters > opticalExposure.largestPointAreaSquareMeters) {
                opticalExposure.largestPointAreaSquareMeters = componentAreaSquareMeters;
                opticalExposure.largestPoint = point;
            }
        }
    }

    if (components.empty()) {
        return std::nullopt;
    }
    const double strongestAreaSquareMeters = largestArea(components);
    if (!(strongestAreaSquareMeters > 0) || !std::isfinite(strongestAreaSquareMeters)) {
        return std::unexpected("unrepresentable voxel material exposure");
    }
    // Both maps are ordered by their tie-break keys. Equal optical states share an area even after a split.
    const auto selected = selectByArea(components, strongestAreaSquareMeters);
    const auto& opticalStates = selected->second.opticalStates;
    const auto representative = selectByArea(opticalStates, largestArea(opticalStates));
    return VoxelMaterialSource{selected->first, representative->second.largestPoint, representative->first.first,
                               representative->first.second};
}
} // namespace derivean::render
