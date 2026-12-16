#pragma once

#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"
#include "crustal-tectonics/schema/CrustalTectonicsConfiguration.hpp"
#include "crustal-tectonics/schema/PlanetaryMorphologyMemory.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <expected>
#include <span>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalTectonics {

struct CrustalDeformationSummary {
    double totalTransferredCrustalMassKilograms = 0.0;
    double advectionEnergyResidualJoules = 0.0;
    double clippedVolumeCubicMeters = 0.0;
    std::uint32_t substepCount = 0U;
    bool massTransferred = false;
};

// Conservatively thickens surface lithosphere (layer K-1) at converging margins (mountain ranges)
// and thins lithosphere at diverging margins (rifts/trenches) coupled to upper-mantle convection,
// balanced by gravitational thin-plate flexural spreading (Turcotte & Schubert 2014 Ch. 3 & 6).
[[nodiscard]] std::expected<CrustalDeformationSummary, std::string> applyCrustalDeformation(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const double> upperMantleEdgeVelocitiesMetersPerSecond,
    std::span<const double> cellCreepingViscositiesPascalSeconds, const LithosphericStressField& stressField,
    double durationSeconds, const CrustalTectonicsConfiguration& configuration, std::stop_token cancellation = {},
    PlanetaryMorphologyMemory* morphologyMemory = nullptr, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalTectonics
