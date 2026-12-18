#pragma once

#include "thermal-evolution/fn/EvaluateCellEnergyModel.hpp"
#include "thermal-evolution/fn/EvaluateMagmaOceanTransport.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/schema/ConductanceNetwork.hpp"
#include "thermal-evolution/schema/SurfaceLidModel.hpp"
#include "thermal-evolution/schema/ThermalEnergyLedger.hpp"
#include "thermal-evolution/schema/ThermalStepConfiguration.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::thermalEvolution {

struct ResidualEvaluation {
    double maximumScaledResidual = 0.0;
    double scaledMeritNormSquared = 0.0;
};

[[nodiscard]] std::expected<void, std::string> validateThermalStepConfiguration(
    const ThermalStepConfiguration& configuration);

// Evaluates the Backward Euler nonlinear residual F(T) and optionally its diagonal Jacobian
// contribution dU_i/dT_i + h * d(P_emit,i)/dT_i in canonical cell and CSR neighbor order.
[[nodiscard]] ResidualEvaluation evaluateBackwardEulerResidual(
    const ConductanceNetwork& network, const CellCaloricTable& caloricTable, const SurfaceLidModel& surfaceLidModel,
    std::span<const double> initialEnergiesJoules, std::span<const double> radiogenicEnergiesJoules,
    std::span<const double> solarPowersWatts, std::span<const double> cellEnergyScalesJoules,
    std::span<const double> temperaturesKelvin, double substepSeconds, double spaceTemperatureFourth,
    std::vector<double>& residualOut, std::vector<double>* diagonalBaseOut, core::WorkQueue* workQueue = nullptr,
    std::vector<MagmaOceanInterfaceFlux>* magmaOceanFluxesOut = nullptr);

// Selects the next deterministic adaptive substep duration bounded by the maximum fractional
// temperature change rate and guaranteed geometric coverage of the remaining interval budget.
[[nodiscard]] double computeAdaptiveSubstepSeconds(
    const ConductanceNetwork& network, const CellCaloricTable& caloricTable, const SurfaceLidModel& surfaceLidModel,
    std::span<const double> radiogenicPowersWatts, std::span<const double> solarPowersWatts,
    std::span<const double> temperaturesKelvin, double spaceTemperatureFourth, double remainingSeconds,
    std::uint32_t substepsRemaining, double maximumRelativeTemperatureChange, core::WorkQueue* workQueue = nullptr);

[[nodiscard]] std::expected<ThermalEnergyLedger, std::string> verifyAndAssembleThermalLedger(
    std::span<const double> initialEnergiesJoules, std::span<const double> finalEnergiesJoules,
    double initialEnergyTotal, double solarJoules, double radiogenicJoules, double tidalJoules, double radiatedJoules,
    double conductionResidualJoules, double algebraicNetChange, double relativeTolerance, std::uint32_t substepCount,
    std::uint32_t totalNewtonIterations, std::uint32_t totalLinearIterations);

} // namespace derivean::simulation::thermalEvolution
