#pragma once

#include <cmath>
#include <cstddef>
#include <span>
#include <vector>

namespace derivean::simulation::columnClimate {

// Safely packs a double solver solution into a committed PlanetColumns float warm-start vector, guaranteeing finite
// values (and non-negativity when clampNonNegative is true) for strict state validation and exact replay parity.
inline void commitFloatWarmStartVector(std::span<const double> sourceValues, std::vector<float>& targetFloatWarmStart,
                                       bool clampNonNegative) {
    const std::size_t cellCount = sourceValues.size();
    targetFloatWarmStart.resize(cellCount);
    for (std::size_t index = 0U; index < cellCount; ++index) {
        const double rawValue = sourceValues[index];
        float packedValue = 0.0F;
        if (std::isfinite(rawValue)) {
            const float narrowed = static_cast<float>(rawValue);
            if (std::isfinite(narrowed) && (!clampNonNegative || narrowed >= 0.0F)) {
                packedValue = narrowed;
            }
        }
        targetFloatWarmStart[index] = packedValue;
    }
}

} // namespace derivean::simulation::columnClimate
