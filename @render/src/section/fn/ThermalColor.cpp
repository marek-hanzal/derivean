#include "section/fn/ThermalColor.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "thermodynamic-graph/fn/UniformThermodynamicInput.hpp"
#include "thermodynamic-graph/schema/ThermodynamicReading.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <format>
#include <numbers>

namespace derivean::render {
std::expected<ThermalProjection, std::string> projectTemperatures(
    const simulation::thermal::ThermodynamicView& readings) {
    if (!readings || !readings->states.value) {
        return std::unexpected("thermal projection needs a committed reading");
    }
    return projectTemperatures(readings->fields, *readings->states.value);
}

std::expected<ThermalProjection, std::string> projectTemperatures(
    const std::shared_ptr<const world::MaterialFields>& fields,
    std::span<const simulation::thermodynamics::ThermodynamicState> states) {
    if (!fields || states.size() != fields->extents.size()) {
        return std::unexpected("thermal projection needs one committed result per point");
    }
    if (simulation::thermal::hasThermodynamicFieldGradients(fields->fieldGradients)) {
        return std::unexpected("Thermal projection requires uniform component and internal energy densities");
    }
    ThermalProjection projection{fields, {}};
    projection.blackbodyRadiances.reserve(fields->extents.size());
    for (std::size_t point = 0; point < states.size(); ++point) {
        const auto& state = states[point];
        if (state.purpose != simulation::thermodynamics::EvaluationPurpose::occupiedVolume) {
            return std::unexpected(
                std::format("revision {} point {} lacks occupied thermodynamics", fields->revision, point));
        }
        const auto radiance = simulation::material::blackbodyRadiance(state.temperatureKelvin);
        if (!radiance) {
            return std::unexpected(std::format("revision {} point {} at {} K: {}", fields->revision, point,
                                               state.temperatureKelvin, radiance.error()));
        }
        projection.blackbodyRadiances.push_back(*radiance);
    }
    return projection;
}

std::expected<double, std::string> thermalIncidenceCosine(const ThermalLighting& lighting,
                                                          world::Vector3Double outward) {
    const auto& [emissivity, irradiance, towardLight, halfResponse, reflectionExposure] = lighting;
    if (!(emissivity >= 0 && emissivity <= 1) || !(irradiance >= 0) || !std::isfinite(irradiance) ||
        !(halfResponse > 0) || !std::isfinite(halfResponse) || !(reflectionExposure > 0) ||
        !std::isfinite(reflectionExposure)) {
        return std::unexpected(
            "expected emissivity in [0,1], finite nonnegative irradiance and positive camera responses");
    }
    const double normalLength = world::computeVectorLength(outward);
    const double lightLength = world::computeVectorLength(towardLight);
    if (!(normalLength > 0) || !std::isfinite(normalLength) || !(lightLength > 0) || !std::isfinite(lightLength)) {
        return std::unexpected("thermal surface and light directions must have finite nonzero length");
    }

    return world::computeDotProduct(world::scaleVector(outward, 1 / normalLength),
                                    world::scaleVector(towardLight, 1 / lightLength));
}

std::expected<SDL_FColor, std::string> thermalColor(simulation::material::LinearRgbColor blackbody,
                                                    const ThermalLighting& lighting, world::Vector3Double outward) {
    const auto cosine = thermalIncidenceCosine(lighting, outward);
    if (!cosine) {
        return std::unexpected(cosine.error());
    }
    const auto& [emissivity, irradiance, towardLight, halfResponse, reflectionExposure] = lighting;
    // Diffuse grey surface, CIE 17-24-008 and 17-24-063. Only the incident term carries a cosine.
    const double reflected = (1 - emissivity) * irradiance / std::numbers::pi * std::max(*cosine, 0.0);
    // Separate camera exposures keep a faint reflection visible on incandescent matter.
    const double exposedReflection = reflectionExposure * reflected;
    const double red = emissivity * blackbody.redChannel + exposedReflection;
    const double green = emissivity * blackbody.greenChannel + exposedReflection;
    const double blue = emissivity * blackbody.blueChannel + exposedReflection;
    const double denominator = halfResponse + std::max({red, green, blue, 0.0});
    if (!std::isfinite(denominator) || !std::isfinite(red) || !std::isfinite(green) || !std::isfinite(blue)) {
        return std::unexpected("unrepresentable thermal surface radiance or exposure");
    }

    // Map display gamut only after linear addition. ICC sRGB encoding for an ordinary UNORM target.
    const auto encode = [denominator](double channel) {
        const double linear = std::max(0.0, channel) / denominator;
        return static_cast<float>(linear <= 0.0031308 ? 12.92 * linear : 1.055 * std::pow(linear, 1 / 2.4) - 0.055);
    };
    return SDL_FColor{encode(red), encode(green), encode(blue), 1};
}
} // namespace derivean::render
