#include "thermodynamics/fn/RecoverVolumeEnergyInternal.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <format>
#include <limits>
#include <utility>

namespace derivean::simulation::thermodynamics::detail {
namespace {

constexpr double machineEpsilon = std::numeric_limits<double>::epsilon();

} // namespace

ThermodynamicError makePressureLimitError(const BoundComposition& composition, double targetVolumeCubicMeters) {
    const double maximumPressure = composition.maximumPressurePascals;
    const double beyondLimit = std::nextafter(maximumPressure, std::numeric_limits<double>::infinity());
    return ThermodynamicError{ThermodynamicFailure::unsupportedState,
                              std::format("Occupied volume {} m^3 exceeds maximum supported pressure {} Pa",
                                          targetVolumeCubicMeters, maximumPressure),
                              pressureLimitingComponents(composition, beyondLimit)};
}

// Refines any pressure estimate near the root to the unique canonical leaf of the complete IEEE-754 dyadic binary
// tree over [0, 2^63). Expanding the aligned dyadic block [L, R) = [q * 2^k, (q + 1) * 2^k) until
// V(L) > V_target + 6*eps*V_target and V(R) < V_target - 6*eps*V_target guarantees that both cold-start and
// warm-start paths descend through nested dyadic ancestors and evaluate identical midpoints even if SIMD
// transcendentals (Highway Log1p/Exp) introduce a 1-2 ULP local non-monotonicity inside the root crossing band.
std::expected<std::pair<double, double>, ThermodynamicError> refineCanonicalDyadicRoot(
    const BoundComposition& composition, double estimatePressurePascals, double localDerivativeCubicMetersPerPascal,
    double targetVolumeCubicMeters, double internalEnergyJoules) {
    const double maximumPressure = composition.maximumPressurePascals;
    const std::uint64_t maximumPressureBits = std::bit_cast<std::uint64_t>(maximumPressure);
    const double clampedEstimate = std::clamp(estimatePressurePascals, 0.0, maximumPressure);
    const std::uint64_t anchorBits = std::bit_cast<std::uint64_t>(clampedEstimate);
    const double safetyBandVolume = 6.0 * machineEpsilon * targetVolumeCubicMeters;
    const double upperSafetyVolume = targetVolumeCubicMeters + safetyBandVolume;
    const double lowerSafetyVolume = targetVolumeCubicMeters - safetyBandVolume;

    unsigned blockBitWidth = 5U;
    if (std::isfinite(localDerivativeCubicMetersPerPascal) && localDerivativeCubicMetersPerPascal < 0.0 &&
        clampedEstimate > 0.0) {
        const double localUnitInLastPlace =
            std::nextafter(clampedEstimate, std::numeric_limits<double>::infinity()) - clampedEstimate;
        if (localUnitInLastPlace > 0.0) {
            const double halfBandPascals =
                (12.0 * machineEpsilon * targetVolumeCubicMeters) / (-localDerivativeCubicMetersPerPascal);
            const double estimatedUnitsInLastPlace = std::clamp(halfBandPascals / localUnitInLastPlace, 8.0, 1.0e15);
            blockBitWidth = std::clamp<unsigned>(
                static_cast<unsigned>(std::bit_width(static_cast<std::uint64_t>(estimatedUnitsInLastPlace))) + 1U, 3U,
                52U);
        }
    }

    auto evaluateFullAtPressure = [&](double pressurePascals) {
        return evaluateVolumeTemperatureAndDerivativeAtPressure(composition, pressurePascals, internalEnergyJoules);
    };

    std::uint64_t lowerBits = 0U;
    std::uint64_t upperBits = 0U;
    double upperTemperatureKelvin = 0.0;
    ConstantTemperatureVolumeContext constantContext{};
    while (true) {
        if (blockBitWidth >= 63U) {
            blockBitWidth = 63U;
            lowerBits = 0U;
            upperBits = std::uint64_t{1U} << 63U;
            constantContext =
                prepareConstantTemperatureVolumeContext(composition, 0.0, maximumPressure, internalEnergyJoules);
            const auto zeroEvaluation = evaluateFullAtPressure(0.0);
            if (zeroEvaluation.volumeCubicMeters <= targetVolumeCubicMeters) {
                return std::pair<double, double>{0.0, zeroEvaluation.temperatureKelvin};
            }
            break;
        }
        const std::uint64_t blockSize = std::uint64_t{1U} << blockBitWidth;
        lowerBits = anchorBits & ~(blockSize - 1U);
        upperBits = lowerBits + blockSize;

        const double blockLowerPressure = std::bit_cast<double>(lowerBits);
        const double blockUpperPressure = std::bit_cast<double>(std::min(upperBits, maximumPressureBits));
        constantContext = prepareConstantTemperatureVolumeContext(composition, blockLowerPressure, blockUpperPressure,
                                                                  internalEnergyJoules);

        bool lowerSafe = false;
        if (lowerBits == 0U) {
            if (constantContext.valid) {
                const double zeroVolume = evaluateVolumeAtConstantTemperature(composition, constantContext, 0.0);
                if (zeroVolume <= targetVolumeCubicMeters) {
                    return std::pair<double, double>{0.0, constantContext.temperatureKelvin};
                }
            } else {
                const auto zeroEvaluation = evaluateFullAtPressure(0.0);
                if (zeroEvaluation.volumeCubicMeters <= targetVolumeCubicMeters) {
                    return std::pair<double, double>{0.0, zeroEvaluation.temperatureKelvin};
                }
            }
            lowerSafe = true;
        } else {
            const double lowerVolume =
                constantContext.valid
                    ? evaluateVolumeAtConstantTemperature(composition, constantContext, blockLowerPressure)
                    : evaluateFullAtPressure(blockLowerPressure).volumeCubicMeters;
            lowerSafe = lowerVolume > upperSafetyVolume;
        }

        bool upperSafe = false;
        if (upperBits > maximumPressureBits) {
            upperSafe = true;
        } else if (constantContext.valid) {
            const double upperVolume =
                evaluateVolumeAtConstantTemperature(composition, constantContext, blockUpperPressure);
            upperSafe = upperVolume < lowerSafetyVolume;
            if (upperSafe) {
                upperTemperatureKelvin = constantContext.temperatureKelvin;
            }
        } else {
            const auto upperEvaluation = evaluateFullAtPressure(blockUpperPressure);
            upperSafe = upperEvaluation.volumeCubicMeters < lowerSafetyVolume;
            if (upperSafe) {
                upperTemperatureKelvin = upperEvaluation.temperatureKelvin;
            }
        }

        if (lowerSafe && upperSafe) {
            break;
        }
        ++blockBitWidth;
    }

    if (upperBits > maximumPressureBits) {
        const double maximumVolume =
            constantContext.valid ? evaluateVolumeAtConstantTemperature(composition, constantContext, maximumPressure)
                                  : evaluateFullAtPressure(maximumPressure).volumeCubicMeters;
        if (maximumVolume > targetVolumeCubicMeters) {
            return std::unexpected(makePressureLimitError(composition, targetVolumeCubicMeters));
        }
        upperTemperatureKelvin = constantContext.valid ? constantContext.temperatureKelvin
                                                       : evaluateFullAtPressure(maximumPressure).temperatureKelvin;
    }

    double solvedTemperatureKelvin = constantContext.valid ? constantContext.temperatureKelvin : upperTemperatureKelvin;
    for (unsigned step = blockBitWidth; step > 0U; --step) {
        const std::uint64_t halfSpan = std::uint64_t{1U} << (step - 1U);
        const std::uint64_t midpointBits = lowerBits + halfSpan;
        if (midpointBits > maximumPressureBits) {
            upperBits = midpointBits;
            continue;
        }
        const double midpointPressure = std::bit_cast<double>(midpointBits);
        if (constantContext.valid) {
            const double midpointVolume =
                evaluateVolumeAtConstantTemperature(composition, constantContext, midpointPressure);
            if (midpointVolume > targetVolumeCubicMeters) {
                lowerBits = midpointBits;
            } else {
                upperBits = midpointBits;
            }
        } else {
            const auto midpointEvaluation = evaluateFullAtPressure(midpointPressure);
            if (midpointEvaluation.volumeCubicMeters > targetVolumeCubicMeters) {
                lowerBits = midpointBits;
            } else {
                upperBits = midpointBits;
                solvedTemperatureKelvin = midpointEvaluation.temperatureKelvin;
            }
        }
    }

    if (upperBits > maximumPressureBits) {
        return std::unexpected(makePressureLimitError(composition, targetVolumeCubicMeters));
    }
    const double solvedPressurePascals = std::bit_cast<double>(upperBits);
    if (!constantContext.valid) {
        solvedTemperatureKelvin = evaluateFullAtPressure(solvedPressurePascals).temperatureKelvin;
    }
    return std::pair<double, double>{solvedPressurePascals, solvedTemperatureKelvin};
}

} // namespace derivean::simulation::thermodynamics::detail
