#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-tectonics/fn/AdvanceBuoyantMeltColumn.hpp"
#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"
#include "crustal-tectonics/schema/CrustalTectonicsConfiguration.hpp"
#include "crustal-tectonics/schema/PlanetaryMorphologyMemory.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <stop_token>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalTectonics {

struct BuoyantMeltAscentSummary {
    double eruptedVolcanicMassKilograms = 0.0;
    double emergedSurfaceFluidVolumeCubicMeters = 0.0;
    double netRadialVolumeDeltaCubicMeters = 0.0;
    double exsolvedVolatileVolumeCubicMeters = 0.0;
    double advectionEnergyResidualJoules = 0.0;
    double clippedVolcanicVolumeCubicMeters = 0.0;
    std::uint32_t activeVolcanicColumnCount = 0U;
    std::vector<crustalSurface::SurfaceFluidSourceRecord> surfaceFluidSources;
    bool massTransferred = false;
};

// Evaluates McKenzie (1984) Darcy buoyant magma ascent from partially molten upper-mantle cells
// (layer K-2, or K-3 when K-2 is sub-threshold) wherever liquidMassFraction > meltPercolationThreshold
// beneath active tectonic pathways (extensional rifts, hot mantle plumes, or convergent subduction arcs).
// Conservatively transfers liquid species mass + liquid enthalpy upward into surface layer K-1 paired
// with solid crustal return downward, conserving all species masses and total internal energy exactly.
[[nodiscard]] std::expected<BuoyantMeltAscentSummary, std::string> applyBuoyantMeltAscent(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws,
    std::span<const double> upperMantleRadialVelocitiesMetersPerSecond, LithosphericStressField& stressField,
    double durationSeconds, const CrustalTectonicsConfiguration& configuration, std::stop_token cancellation = {},
    PlanetaryMorphologyMemory* morphologyMemory = nullptr, core::WorkQueue* workQueue = nullptr,
    std::span<const double> authoritativeColumnCrustThicknessMeters = {},
    std::span<const crustalSurface::CrustalColumnThicknessBreakdown> authoritativeColumnCrustBreakdowns = {});

} // namespace derivean::simulation::crustalTectonics
