#pragma once
#include "matter/schema/ComponentMass.hpp"
#include "thermodynamics/schema/BoundComposition.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/EvaluationPurpose.hpp"
#include "thermodynamics/schema/ThermodynamicError.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include "thermodynamics/schema/ValidatedLawTable.hpp"
#include <expected>
#include <span>
#include <vector>

namespace derivean::simulation::thermodynamics {
[[nodiscard]] std::span<const BoundComponent> activeComponents(const BoundComposition& composition);

[[nodiscard]] std::expected<ValidatedLawTable, ThermodynamicError> validateComponentLaws(
    std::span<const ComponentLaw> laws);

// Validates a complete planetary catalog: unique valid laws, T_solidus < T_liquidus, and every non-zero
// partial-melt or metamorphic product resolves to a distinct same-family component in the catalog.
[[nodiscard]] std::expected<ValidatedLawTable, ThermodynamicError> validateClosedComponentLawCatalog(
    std::span<const ComponentLaw> laws);

[[nodiscard]] const ComponentLaw* findValidatedComponentLaw(const ValidatedLawTable& validatedLaws,
                                                            std::uint32_t componentKey) noexcept;

[[nodiscard]] std::expected<BoundComposition, ThermodynamicError> bindComposition(
    std::span<const world::ComponentMass> components, const ValidatedLawTable& validatedLaws);

[[nodiscard]] std::expected<BoundComposition, ThermodynamicError> bindComposition(
    std::span<const world::ComponentMass> components, std::span<const ComponentLaw> laws);

inline void sortSmallDoubleValues(std::span<double> values) noexcept {
    const std::size_t count = values.size();
    for (std::size_t index = 1U; index < count; ++index) {
        const double key = values[index];
        std::size_t position = index;
        while (position > 0U && values[position - 1U] > key) {
            values[position] = values[position - 1U];
            --position;
        }
        values[position] = key;
    }
}

[[nodiscard]] std::vector<std::uint32_t> pressureLimitingComponents(const BoundComposition& composition,
                                                                    double pressurePascals);

[[nodiscard]] std::vector<std::uint32_t> temperatureLimitingComponents(const BoundComposition& composition,
                                                                       double temperatureKelvin);

[[nodiscard]] double solveTemperatureForInternalEnergy(const BoundComposition& composition, double pressurePascals,
                                                       double internalEnergyJoules);

struct VolumeTemperatureDerivative {
    double volumeCubicMeters = 0.0;
    double temperatureKelvin = 0.0;
    double volumePressureDerivativeCubicMetersPerPascal = 0.0;
};

struct ZeroPressureAnchor {
    double volumeCubicMeters = 0.0;
    double temperatureKelvin = 0.0;
    double effectiveBulkModulusPascals = 0.0;
    double effectiveBulkModulusDerivative = 0.0;
};

// Lightweight precomputed context for constant-temperature (pure-solid or pure-liquid) bracket bisection:
// evaluates the exact bitwise volume of evaluateVolumeTemperatureAndDerivativeAtPressure without Simon-Glatzel
// transcendentals, temperature solves, or derivative calculations.
struct ConstantTemperatureVolumeContext {
    bool valid = false;
    double temperatureKelvin = 0.0;
    std::size_t itemCount = 0U;
    std::size_t logarithmCount = 0U;
    std::array<std::size_t, inlineCompositionCapacity> logarithmSlot{};
    std::array<std::uint8_t, inlineCompositionCapacity> hasCompressionLogarithm{};
    std::array<double, inlineCompositionCapacity> meltingExpansionFactors{};
    std::array<double, inlineCompositionCapacity> thermalDeltaVolumes{};
};

[[nodiscard]] ZeroPressureAnchor evaluateZeroPressureAnchor(const BoundComposition& composition,
                                                            double internalEnergyJoules);

[[nodiscard]] ConstantTemperatureVolumeContext prepareConstantTemperatureVolumeContext(
    const BoundComposition& composition, double lowerPressurePascals, double upperPressurePascals,
    double internalEnergyJoules) noexcept;

[[nodiscard]] double evaluateVolumeAtConstantTemperature(const BoundComposition& composition,
                                                         const ConstantTemperatureVolumeContext& context,
                                                         double pressurePascals) noexcept;

[[nodiscard]] std::pair<double, double> evaluateVolumeAndTemperatureAtPressure(const BoundComposition& composition,
                                                                               double pressurePascals,
                                                                               double internalEnergyJoules);

[[nodiscard]] VolumeTemperatureDerivative evaluateVolumeTemperatureAndDerivativeAtPressure(
    const BoundComposition& composition, double pressurePascals, double internalEnergyJoules);

[[nodiscard]] std::expected<ThermodynamicState, ThermodynamicError> buildThermodynamicState(
    const BoundComposition& composition, double pressurePascals, double temperatureKelvin, EvaluationPurpose purpose);
} // namespace derivean::simulation::thermodynamics
