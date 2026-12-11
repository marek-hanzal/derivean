#pragma once

#include <cmath>
#include <cstddef>
#include <span>

namespace derivean::simulation::secularThermal {

[[nodiscard]] inline bool areDualLayerMantleFieldsValid(std::size_t cellCount,
                                                        std::span<const double> upperMantleColumnMasses,
                                                        double lowerMantleColumnMassKilogramsPerSquareMeter,
                                                        std::span<const double> upperMantleEnthalpies,
                                                        std::span<const double> lowerMantleEnthalpies,
                                                        std::span<const double> upperMantleTemperatures,
                                                        std::span<const double> lowerMantleTemperatures) noexcept {
    if (cellCount == 0U || upperMantleColumnMasses.size() != cellCount ||
        !std::isfinite(lowerMantleColumnMassKilogramsPerSquareMeter) ||
        lowerMantleColumnMassKilogramsPerSquareMeter <= 0.0 || upperMantleEnthalpies.size() != cellCount ||
        lowerMantleEnthalpies.size() != cellCount || upperMantleTemperatures.size() != cellCount ||
        lowerMantleTemperatures.size() != cellCount) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(upperMantleColumnMasses[cellIndex]) || upperMantleColumnMasses[cellIndex] <= 0.0 ||
            !std::isfinite(upperMantleEnthalpies[cellIndex]) || !std::isfinite(lowerMantleEnthalpies[cellIndex]) ||
            !std::isfinite(upperMantleTemperatures[cellIndex]) || !std::isfinite(lowerMantleTemperatures[cellIndex])) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool areOptionalRadiogenicSpansValid(std::size_t cellCount,
                                                          std::span<const double> upperMantleRadiogenicMasses,
                                                          std::span<const double> lowerMantleRadiogenicMasses,
                                                          bool& radiogenicActiveOut) noexcept {
    radiogenicActiveOut = false;
    if (upperMantleRadiogenicMasses.empty() && lowerMantleRadiogenicMasses.empty()) {
        return true;
    }
    if (upperMantleRadiogenicMasses.size() != cellCount || lowerMantleRadiogenicMasses.size() != cellCount) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(upperMantleRadiogenicMasses[cellIndex]) || upperMantleRadiogenicMasses[cellIndex] < 0.0 ||
            !std::isfinite(lowerMantleRadiogenicMasses[cellIndex]) || lowerMantleRadiogenicMasses[cellIndex] < 0.0) {
            return false;
        }
    }
    radiogenicActiveOut = true;
    return true;
}

} // namespace derivean::simulation::secularThermal
