#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/fn/ApplyBuoyantMeltAscent.hpp"
#include "crustal-tectonics/fn/ApplyCrustalDeformation.hpp"
#include "crustal-tectonics/fn/ApplyPetrologicReactions.hpp"
#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"
#include "crustal-tectonics/fn/VerifyTectonicsConservation.hpp"
#include "crustal-tectonics/schema/CrustalTectonicsConfiguration.hpp"
#include "crustal-tectonics/schema/CrustalTectonicsResult.hpp"
#include "mantle-convection/schema/MantleConvectionLedger.hpp"
#include "radial-mechanics/fn/SolveHydrostaticEquilibrium.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <expected>
#include <span>
#include <stop_token>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalTectonics {

// Couples the 3D mantle column step into the authoritative L_surface 2D crustal tier and assembles the final
// TectonicsLedger and CrustalTectonicsResult.
[[nodiscard]] std::expected<CrustalTectonicsResult, std::string> finalizeTectonicsStepAndCrustalSurface(
    world::MaterialFields workingFields, std::vector<thermodynamics::ThermodynamicState> finalStates,
    PlanetaryMorphologyMemory workingMorphology, LithosphericStressField stressField,
    std::span<const double> upperMantleDynamicPressurePascals,
    const mantleConvection::MantleConvectionLedger& convectionLedger, const CrustalDeformationSummary& crustalSummary,
    const BuoyantMeltAscentSummary& volcanicSummary, const PetrologicReactionSummary& petrologicSummary,
    const radialMechanics::HydrostaticRelaxationSummary& hydrostaticSummary,
    const TectonicsConservationAudit& conservation, const time::PhysicalInterval& interval, double durationSeconds,
    std::span<const thermodynamics::ComponentLaw> laws, const CrustalTectonicsConfiguration& configuration,
    const crustalSurface::CrustalSurfaceState* priorCrustalSurface, std::stop_token cancellation,
    core::WorkQueue* workQueue);

} // namespace derivean::simulation::crustalTectonics
