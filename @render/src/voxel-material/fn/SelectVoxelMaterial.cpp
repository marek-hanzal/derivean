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
struct ComponentExposure {
    world::CompensatedSum areaSquareMeters;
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
            const VoxelMaterialSource source{phases.component, point, state.temperatureKelvin,
                                             phases.liquidVolumeCubicMeters / componentVolumeCubicMeters};
            auto& component =
                components.try_emplace(phases.component, ComponentExposure{{}, componentAreaSquareMeters, source})
                    .first->second;
            world::accumulate(component.areaSquareMeters, componentAreaSquareMeters);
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
    // Compare each component against the same maximum before applying the stable key tie-break.
    const auto strongest = std::ranges::max_element(components, {}, [](const auto& entry) {
        return world::combined(entry.second.areaSquareMeters);
    });
    const double strongestAreaSquareMeters = world::combined(strongest->second.areaSquareMeters);
    if (!(strongestAreaSquareMeters > 0) || !std::isfinite(strongestAreaSquareMeters)) {
        return std::unexpected("unrepresentable voxel material exposure");
    }
    constexpr double relativeAreaRoundoff = 32 * std::numeric_limits<double>::epsilon();
    const auto selected = std::ranges::find_if(components, [&](const auto& entry) {
        return strongestAreaSquareMeters - world::combined(entry.second.areaSquareMeters) <=
               relativeAreaRoundoff * strongestAreaSquareMeters;
    });
    return selected->second.representative;
}
} // namespace derivean::render
