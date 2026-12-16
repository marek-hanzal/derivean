#pragma once

#include "crustal-tectonics/fn/AdvanceVolcanicColumn.hpp"
#include "crustal-tectonics/fn/ProbeUpperMantleMelt.hpp"
#include "crustal-tectonics/schema/CrustalTectonicsConfiguration.hpp"
#include "crustal-tectonics/schema/TectonicColumnDiagnostics.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <span>

namespace derivean::simulation::crustalTectonics {

struct VolcanicRateSample {
    UpperMantleMeltProbe meltProbe{};
    double conduitTransmittance = 0.0;
    double excessMeltVolumeCubicMeters = 0.0;
    double darcyEruptionSpeedMetersPerSecond = 0.0;
};

// Evaluates local adjacent-layer (K-2 -> K-1) buoyant Darcy melt ascent speed and conduit transmittance,
// optionally updating the live Stefan conductive surface lid thickness during multi-substep eruptions.
[[nodiscard]] VolcanicRateSample evaluateVolcanicColumnRate(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, const TectonicColumnDiagnostics& columnDiagnostics,
    const VolcanicColumnContext& context, const CrustalTectonicsConfiguration& configuration,
    double minimumLocalSourceVolumeCubicMeters, bool updateSurfaceLid);

} // namespace derivean::simulation::crustalTectonics
