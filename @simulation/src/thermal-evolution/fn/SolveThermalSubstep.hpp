#pragma once

#include "matter/schema/CompensatedSum.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermal-evolution/fn/EvaluateCellEnergyModel.hpp"
#include "thermal-evolution/fn/EvaluateMagmaOceanTransport.hpp"
#include "thermal-evolution/fn/SolveLinearThermalSystem.hpp"
#include "thermal-evolution/fn/SolveMagmaOceanLinearSystem.hpp"
#include "thermal-evolution/schema/ConductanceNetwork.hpp"
#include "thermal-evolution/schema/SurfaceLidModel.hpp"
#include "thermal-evolution/schema/ThermalStepConfiguration.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::thermalEvolution {

// Reusable scratch buffers across adaptive substeps to avoid repeated heap allocations.
struct ThermalSubstepWorkspace {
    LinearSolverWorkspace linear;
    MagmaOceanLinearSolverWorkspace magmaOceanLinear;
    std::vector<double> cellEnergyScalesJoules;
    std::vector<double> trialTemperaturesKelvin;
    std::vector<double> candidateTemperaturesKelvin;
    std::vector<double> residualJoules;
    std::vector<double> candidateResidualJoules;
    std::vector<double> diagonalBaseJoulesPerKelvin;
    std::vector<double> candidateDiagonalBaseJoulesPerKelvin;
    std::vector<double> rightHandSideJoules;
    std::vector<double> temperatureDeltaKelvin;
    std::vector<double> chunkMaximumSteps;
    std::vector<world::CompensatedSum> cellConductionChanges;
    std::vector<MagmaOceanInterfaceFlux> magmaOceanFluxes;
    std::vector<MagmaOceanInterfaceFlux> candidateMagmaOceanFluxes;
};

struct ThermalSubstepLedger {
    double solarEnergyInputJoules = 0.0;
    double radiogenicEnergyInputJoules = 0.0;
    double radiatedEnergyOutputJoules = 0.0;
    double internalConductionResidualJoules = 0.0;
    double algebraicNetEnergyChangeJoules = 0.0;
    std::uint32_t newtonIterations = 0U;
    std::uint32_t linearIterations = 0U;
};

// Solves one unconditionally stable implicit Backward Euler thermal substep using damped Newton
// iteration with deterministic Jacobi-PCG and commits exact antisymmetric paired conductive fluxes.
[[nodiscard]] std::expected<ThermalSubstepLedger, std::string> solveThermalSubstep(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    const ConductanceNetwork& network, const SurfaceLidModel& surfaceLidModel,
    std::span<const double> radiogenicEnergiesJoules, std::span<const double> solarPowersWatts, double substepSeconds,
    const ThermalStepConfiguration& configuration, CellCaloricTable& caloricTable,
    std::vector<double>& pressuresPascals, std::vector<double>& temperaturesKelvin, std::vector<double>& energiesJoules,
    ThermalSubstepWorkspace& workspace, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::thermalEvolution
