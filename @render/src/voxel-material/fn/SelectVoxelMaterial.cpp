#include "voxel-material/fn/SelectVoxelMaterial.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <map>
#include <tuple>
#include <vector>

namespace derivean::render {
namespace {
struct ComponentExposure {
    double areaSquareMeters;
    double representativeAreaSquareMeters;
    VoxelMaterialSource representative;
};

bool earlierSource(VoxelMaterialSource left, VoxelMaterialSource right) {
    // When coverage ties, physical values keep the texture stable even if the source points are renumbered.
    return std::tie(left.temperatureKelvin, left.liquidVolumeFraction, left.point) <
           std::tie(right.temperatureKelvin, right.liquidVolumeFraction, right.point);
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
        double pointAreaSquareMeters = 0;
        do {
            pointAreaSquareMeters += exposure->areaSquareMeters;
            ++exposure;
        } while (exposure != exposures.end() && exposure->point == point);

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

        for (const auto& phases : state.components) {
            const double componentVolumeCubicMeters = phases.solidVolumeCubicMeters + phases.liquidVolumeCubicMeters;
            if (!(phases.solidVolumeCubicMeters >= 0 && phases.liquidVolumeCubicMeters >= 0) ||
                !(componentVolumeCubicMeters > 0) || !std::isfinite(componentVolumeCubicMeters)) {
                return std::unexpected(std::format("invalid S04 phase volumes for component {} at exposed point {}",
                                                   phases.component, point));
            }
            const double componentAreaSquareMeters =
                pointAreaSquareMeters * (componentVolumeCubicMeters / state.volumeCubicMeters);
            const VoxelMaterialSource source{phases.component, point, state.temperatureKelvin,
                                             phases.liquidVolumeCubicMeters / componentVolumeCubicMeters};
            auto& component =
                components.try_emplace(phases.component, ComponentExposure{0, componentAreaSquareMeters, source})
                    .first->second;
            component.areaSquareMeters += componentAreaSquareMeters;
            if (componentAreaSquareMeters > component.representativeAreaSquareMeters ||
                (componentAreaSquareMeters == component.representativeAreaSquareMeters &&
                 earlierSource(source, component.representative))) {
                component.representativeAreaSquareMeters = componentAreaSquareMeters;
                component.representative = source;
            }
        }
    }

    if (components.empty()) {
        return std::nullopt;
    }
    // Maximum keeps the first result on equality. The map visits smaller component keys first.
    const auto strongest = std::ranges::max_element(components, {}, [](const auto& entry) {
        return entry.second.areaSquareMeters;
    });
    if (!(strongest->second.areaSquareMeters > 0) || !std::isfinite(strongest->second.areaSquareMeters)) {
        return std::unexpected("unrepresentable voxel material exposure");
    }
    return strongest->second.representative;
}
} // namespace derivean::render
