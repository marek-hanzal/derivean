#pragma once

#include "crustal-surface/schema/CrustalSurfaceResult.hpp"
#include "crustal-tectonics/fn/ApplyBuoyantMeltAscent.hpp"
#include "crustal-tectonics/fn/ApplyCrustalDeformation.hpp"
#include "crustal-tectonics/fn/ApplyCrustalSurfaceMantleFeedback.hpp"
#include "crustal-tectonics/fn/ApplyPetrologicReactions.hpp"
#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"
#include "crustal-tectonics/fn/VerifyTectonicsConservation.hpp"
#include "crustal-tectonics/schema/CrustalTectonicsConfiguration.hpp"
#include "crustal-tectonics/schema/CrustalTectonicsResult.hpp"
#include "mantle-convection/schema/MantleConvectionLedger.hpp"
#include "radial-mechanics/fn/SolveHydrostaticEquilibrium.hpp"

#include <expected>
#include <string>
#include <vector>

namespace derivean::simulation::crustalTectonics {

// Assembles the final TectonicsLedger and CrustalTectonicsResult after 3D mantle/tectonics evolution,
// 2D crustal-surface evolution, two-way mantle feedback, and hydrostatic equilibrium have completed.
[[nodiscard]] std::expected<CrustalTectonicsResult, std::string> finalizeTectonicsStepAndCrustalSurface(
    world::MaterialFields workingFields, std::vector<thermodynamics::ThermodynamicState> finalStates,
    PlanetaryMorphologyMemory workingMorphology, LithosphericStressField stressField,
    crustalSurface::CrustalSurfaceResult crustalSurfaceResult,
    const mantleConvection::MantleConvectionLedger& convectionLedger, const CrustalDeformationSummary& crustalSummary,
    const BuoyantMeltAscentSummary& volcanicSummary, const PetrologicReactionSummary& petrologicSummary,
    const CrustalSurfaceMantleFeedbackSummary& mantleFeedbackSummary,
    const radialMechanics::HydrostaticRelaxationSummary& hydrostaticSummary,
    const TectonicsConservationAudit& conservation, const CrustalTectonicsConfiguration& configuration);

} // namespace derivean::simulation::crustalTectonics
