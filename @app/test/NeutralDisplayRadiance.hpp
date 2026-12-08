#pragma once

#include <array>
#include <cmath>

namespace derivean::application::test {

// Invert the neutral-channel AgX curve after undoing the sRGB transfer.
// A non-neutral tint and output quantization make this a radiance estimate.
inline const auto neutralAgxRadianceByByte = [] {
    std::array<double, 256> radiance{};
    for (std::size_t channel = 1U; channel < radiance.size(); ++channel) {
        const double encoded = static_cast<double>(channel) / 255.0;
        const double displayLinear = encoded <= 0.04045 ? encoded / 12.92 : std::pow((encoded + 0.055) / 1.055, 2.4);
        const double displayedContrast = std::pow(displayLinear, 1.0 / 2.2);
        double lower = 0.0;
        double upper = 1.0;
        for (int refinement = 0; refinement < 24; ++refinement) {
            const double midpoint = (lower + upper) * 0.5;
            const double contrast =
                (((((15.5 * midpoint - 40.14) * midpoint + 31.96) * midpoint - 6.868) * midpoint
                + 0.4298) * midpoint + 0.1191) * midpoint - 0.00232;
            if (contrast < displayedContrast) lower = midpoint;
            else upper = midpoint;
        }
        radiance[channel] = std::exp2(-12.47393 + 16.5 * (lower + upper) * 0.5);
    }
    return radiance;
}();

} // namespace derivean::application::test
