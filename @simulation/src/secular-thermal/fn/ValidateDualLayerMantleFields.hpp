#pragma once

#include <cmath>
#include <cstddef>
#include <span>

namespace derivean::simulation::secularThermal {

[[nodiscard]] inline bool areDualLayerMantleFieldsValid(std::size_t cellCount,
                                                        double upperMantleColumnMassKilogramsPerSquareMeter,
                                                        double lowerMantleColumnMassKilogramsPerSquareMeter,
                                                        std::span<const double> upperMantleEnthalpies,
                                                        std::span<const double> lowerMantleEnthalpies,
                                                        std::span<const double> upperMantleTemperatures,
                                                        std::span<const double> lowerMantleTemperatures) noexcept {
    if (cellCount == 0U || !std::isfinite(upperMantleColumnMassKilogramsPerSquareMeter) ||
        upperMantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
        !std::isfinite(lowerMantleColumnMassKilogramsPerSquareMeter) ||
        lowerMantleColumnMassKilogramsPerSquareMeter <= 0.0 || upperMantleEnthalpies.size() != cellCount ||
        lowerMantleEnthalpies.size() != cellCount || upperMantleTemperatures.size() != cellCount ||
        lowerMantleTemperatures.size() != cellCount) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(upperMantleEnthalpies[cellIndex]) || !std::isfinite(lowerMantleEnthalpies[cellIndex]) ||
            !std::isfinite(upperMantleTemperatures[cellIndex]) || !std::isfinite(lowerMantleTemperatures[cellIndex])) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
