#include "material/fn/BlackbodyRadiation.hpp"
#include "material/constant/StandardObserver.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::simulation::material {

std::expected<LinearRgbColor, std::string_view> blackbodyRadiance(double temperatureKelvin) noexcept {
    if (!std::isfinite(temperatureKelvin) || temperatureKelvin <= 0) {
        return std::unexpected("blackbody temperature must be finite and positive in K");
    }

    // CIE S 017:2020, 17-24-005, spectral radiance per metre in vacuum. See docs/credits.md.
    constexpr double planckConstant = 6.62607015e-34;
    constexpr double lightSpeedMetersPerSecond = 299792458;
    constexpr double boltzmannConstant = 1.380649e-23;
    constexpr double numerator = 2 * planckConstant * lightSpeedMetersPerSecond * lightSpeedMetersPerSecond;
    constexpr double secondRadiationConstant = planckConstant * lightSpeedMetersPerSecond / boltzmannConstant;
    constexpr double spacingMeters = 5e-9;
    double tristimulusX = 0;
    double tristimulusY = 0;
    double tristimulusZ = 0;
    for (const auto& [nanometers, matchingX, matchingY, matchingZ] : standardObserver) {
        const double meters = nanometers * 1e-9;
        const double squared = meters * meters;
        const double exponent = secondRadiationConstant / (meters * temperatureKelvin);
        // Beyond 40 the relative correction to exp(-exponent) is below binary64 precision.
        const double occupation = exponent > 40 ? std::exp(-exponent) : 1 / std::expm1(exponent);
        const double radiance = numerator * spacingMeters / (squared * squared * meters) * occupation;
        tristimulusX += radiance * matchingX;
        tristimulusY += radiance * matchingY;
        tristimulusZ += radiance * matchingZ;
    }

    // ICC, Specification of sRGB, A.7. Retain the absolute scale and signed basis coordinates.
    const double red = 3.2406255 * tristimulusX - 1.537208 * tristimulusY - 0.4986286 * tristimulusZ;
    const double green = -0.9689307 * tristimulusX + 1.8757561 * tristimulusY + 0.0415175 * tristimulusZ;
    const double blue = 0.0557101 * tristimulusX - 0.2040211 * tristimulusY + 1.0569959 * tristimulusZ;
    if (!std::isfinite(red) || !std::isfinite(green) || !std::isfinite(blue)) {
        return std::unexpected("blackbody radiance exceeds the representable range");
    }
    if (red == 0 && green == 0 && blue == 0) {
        return std::unexpected("blackbody radiance below the representable range");
    }
    return LinearRgbColor{red, green, blue};
}

LinearRgbColor computeBlackbodyLinearRgb(double temperatureKelvin) noexcept {
    const auto color = blackbodyRadiance(temperatureKelvin).value_or(LinearRgbColor{});
    return {std::max(0.0, color.redChannel), std::max(0.0, color.greenChannel), std::max(0.0, color.blueChannel)};
}

} // namespace derivean::simulation::material
