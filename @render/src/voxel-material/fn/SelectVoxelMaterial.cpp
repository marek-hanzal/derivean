#include "voxel-material/fn/SelectVoxelMaterial.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "voxel-material/constant/VoxelAppearance.hpp"
#include "voxel-material/schema/VoxelMaterialSource.hpp"
#include <algorithm>
#include <bit>
#include <cmath>
#include <format>
#include <limits>
#include <map>
#include <ranges>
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

std::uint64_t textureIdentifier(const VoxelMaterialTexture& texture) {
    // RFC 9923 sections 2 and 5, with a fixed little-endian serialization of each channel.
    std::uint64_t identifier = 14695981039346656037ull;
    for (const auto& texel : {texture.reflectanceAndRoughness, texture.emissionAndGloss}) {
        for (const float channel : texel) {
            const auto bits = std::bit_cast<std::uint32_t>(channel == 0 ? 0.0f : channel);
            for (unsigned shift = 0; shift < 32; shift += 8) {
                identifier = (identifier ^ ((bits >> shift) & 0xffu)) * 1099511628211ull;
            }
        }
    }
    return identifier;
}

std::expected<VoxelMaterialTexture, std::string> materialTexture(const VoxelMaterialSource& source) {
    const auto profile = std::ranges::find(voxelAppearances, source.component, &VoxelComponentAppearance::component);
    const auto& appearance = profile == voxelAppearances.end() ? neutralVoxelAppearance : *profile;
    const auto liquid = static_cast<float>(source.liquidVolumeFraction);
    const auto reflectance = [&](std::size_t channel) {
        return std::lerp(appearance.solid.reflectanceAndRoughness[channel],
                         appearance.liquid.reflectanceAndRoughness[channel], liquid);
    };
    const auto blackbody = simulation::material::blackbodyRadiance(source.temperatureKelvin);
    if (!blackbody) {
        return std::unexpected(std::format("voxel material point {} at {} K: {}", source.point,
                                           source.temperatureKelvin, blackbody.error()));
    }
    const double emissivity =
        std::lerp(appearance.solid.emissivity, appearance.liquid.emissivity, source.liquidVolumeFraction);
    const std::array emitted{blackbody->redChannel * emissivity, blackbody->greenChannel * emissivity,
                             blackbody->blueChannel * emissivity};
    if (!std::ranges::all_of(emitted, [](double channel) {
            return std::abs(channel) <= std::numeric_limits<float>::max();
        })) {
        return std::unexpected(std::format("voxel material point {} has unrepresentable emission", source.point));
    }
    return VoxelMaterialTexture{{reflectance(0), reflectance(1), reflectance(2), reflectance(3)},
                                {static_cast<float>(emitted[0]), static_cast<float>(emitted[1]),
                                 static_cast<float>(emitted[2]),
                                 std::lerp(appearance.solid.gloss, appearance.liquid.gloss, liquid)}};
}

VoxelMaterial selectedMaterial(VoxelMaterialSource source, VoxelMaterialTexture texture) {
    return {texture,      textureIdentifier(texture), source.component,
            source.point, source.temperatureKelvin,   source.liquidVolumeFraction};
}

bool earlierSource(const VoxelMaterialSource& left, const VoxelMaterialSource& right) {
    return std::tie(left.temperatureKelvin, left.liquidVolumeFraction) <
           std::tie(right.temperatureKelvin, right.liquidVolumeFraction);
}

struct TextureExposure {
    world::CompensatedSum areaSquareMeters;
    VoxelMaterialSource source;
};

std::expected<VoxelMaterial, std::string> representative(std::uint32_t key, const ComponentExposure& component) {
    const auto sourceFor = [key](const OpticalState& state, const OpticalExposure& exposure) {
        const auto [temperatureKelvin, liquidVolumeFraction] = state;
        return VoxelMaterialSource{key, exposure.largestPoint, temperatureKelvin, liquidVolumeFraction};
    };
    const auto firstSource = sourceFor(component.firstState, component.firstExposure);
    const auto firstTexture = materialTexture(firstSource);
    if (!firstTexture) {
        return std::unexpected(firstTexture.error());
    }
    if (component.otherStates.empty()) {
        return selectedMaterial(firstSource, *firstTexture);
    }

    // These are the complete finite texels that the renderer will upload, in the two texels.
    const auto textureOrder = [](const VoxelMaterialTexture& left, const VoxelMaterialTexture& right) {
        return std::tie(left.reflectanceAndRoughness, left.emissionAndGloss) <
               std::tie(right.reflectanceAndRoughness, right.emissionAndGloss);
    };
    std::map<VoxelMaterialTexture, TextureExposure, decltype(textureOrder)> textures;
    textures.emplace(*firstTexture, TextureExposure{component.firstExposure.areaSquareMeters, firstSource});
    for (const auto& [state, exposure] : component.otherStates) {
        const auto source = sourceFor(state, exposure);
        const auto texture = materialTexture(source);
        if (!texture) {
            return std::unexpected(texture.error());
        }
        auto& accumulated = textures.try_emplace(*texture, TextureExposure{{}, source}).first->second;
        world::accumulate(accumulated.areaSquareMeters, world::combined(exposure.areaSquareMeters));
        if (earlierSource(source, accumulated.source)) {
            accumulated.source = source;
        }
    }
    const auto area = [](const auto& entry) {
        return world::combined(entry.second.areaSquareMeters);
    };
    const auto strongest = std::ranges::max_element(textures, {}, area);
    const double maximumSquareMeters = area(*strongest);
    auto eligible = textures | std::views::filter([&](const auto& entry) {
                        return maximumSquareMeters - area(entry) <= relativeAreaRoundoff * maximumSquareMeters;
                    });
    const auto selected = std::ranges::min_element(eligible, [](const auto& left, const auto& right) {
        return earlierSource(left.second.source, right.second.source);
    });
    return selectedMaterial(selected->second.source, selected->first);
}
} // namespace

std::expected<std::optional<VoxelMaterial>, std::string> selectVoxelMaterial(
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
            // Keep the first state inline, and add texture areas in physical value order.
            if (opticalState < component.firstState) {
                component.otherStates.emplace(component.firstState, component.firstExposure);
                component.firstState = opticalState;
                component.firstExposure = firstExposure;
            }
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
    auto appearance = representative(selected->first, selected->second);
    if (!appearance) {
        return std::unexpected(std::move(appearance.error()));
    }
    return *appearance;
}
} // namespace derivean::render
