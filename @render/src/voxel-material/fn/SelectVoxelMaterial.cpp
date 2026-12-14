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
    OpticalState firstState;
    OpticalExposure firstExposure;
    std::map<OpticalState, OpticalExposure> otherStates;
};

VoxelMaterialSource representative(std::uint32_t key, const ComponentExposure& component) {
    auto state = component.firstState;
    auto area = world::combined(component.firstExposure.areaSquareMeters);
    auto point = component.firstExposure.largestPoint;
    for (const auto& [candidate, exposure] : component.otherStates) {
        const auto candidateArea = world::combined(exposure.areaSquareMeters);
        if (candidateArea > area || (candidateArea == area && candidate < state)) {
            state = candidate;
            area = candidateArea;
            point = exposure.largestPoint;
        }
    }
    const auto [temperatureKelvin, liquidVolumeFraction] = state;
    return {key, point, temperatureKelvin, liquidVolumeFraction};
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
            const OpticalState opticalState{state.temperatureKelvin,
                                            phases.liquidVolumeCubicMeters / componentVolumeCubicMeters};
            const OpticalExposure firstExposure{{}, componentAreaSquareMeters, point};
            auto& component = components
                                  .try_emplace(phases.component, world::CompensatedSum{}, opticalState, firstExposure,
                                               std::map<OpticalState, OpticalExposure>{})
                                  .first->second;
            world::accumulate(component.areaSquareMeters, componentAreaSquareMeters);
            // Most voxels meet one state per component. Allocate extra entries only for distinct optical states.
            auto& opticalExposure = opticalState == component.firstState
                                        ? component.firstExposure
                                        : component.otherStates.try_emplace(opticalState, firstExposure).first->second;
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
    const auto strongest = std::ranges::max_element(components, {}, [](const auto& entry) {
        return world::combined(entry.second.areaSquareMeters);
    });
    const double strongestAreaSquareMeters = world::combined(strongest->second.areaSquareMeters);
    if (!(strongestAreaSquareMeters > 0) || !std::isfinite(strongestAreaSquareMeters)) {
        return std::unexpected("unrepresentable voxel material exposure");
    }
    const auto selected = std::ranges::find_if(components, [&](const auto& entry) {
        return strongestAreaSquareMeters - world::combined(entry.second.areaSquareMeters) <=
               relativeAreaRoundoff * strongestAreaSquareMeters;
    });
    return representative(selected->first, selected->second);
}
} // namespace derivean::render
